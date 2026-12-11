from sbam.models import Verdict
from sbam.verdict import evaluate_verdict, normalize_verdict


def _base_inputs(primary_depth=80.0, primary_len=5_000_000, j_status="PASS", p_viability="ACCEPTABLE"):
    junction_metrics = {
        "chr1": {
            "length": primary_len,
            "avg_depth": primary_depth,
            "copy_number": 1.0,
            "spanning_score": 0.98 if j_status in ("PASS", "LINEAR") else 0.10,
            "status": j_status,
            "classification": "Primary Chromosome",
        }
    }
    physics_metrics = {
        "chr1": {
            "length": primary_len,
            "symmetry": 176.0 if p_viability == "ACCEPTABLE" else 130.0,
            "viability": p_viability,
            "rotation_status": "ROTATED",
        }
    }
    return junction_metrics, physics_metrics


def test_verdict_enum_only_three_title_case_values():
    assert {v.value for v in Verdict} == {"Accept", "Review", "Fail"}


def test_verdict_clean_accept():
    jm, pm = _base_inputs()
    res = evaluate_verdict(
        junction_metrics=jm,
        physics_metrics=pm,
        motif_results=[],
        masked_bases=0,
        masked_pct=0.0,
        evaluated_bases=5_000_000,
        discordant_bases=0,
        consensus_error_bases=0,
    )
    assert res.verdict == "Accept"
    assert res.verdict_notes == []


def test_verdict_accept_with_notes_low_depth_and_unrotated():
    jm, pm = _base_inputs(primary_depth=20.0)
    pm["chr1"]["rotation_status"] = "UNROTATED"
    res = evaluate_verdict(
        junction_metrics=jm,
        physics_metrics=pm,
        motif_results=[],
        masked_bases=0,
        masked_pct=0.0,
        evaluated_bases=5_000_000,
        consensus_error_bases=0,
    )
    assert res.verdict == "Accept"
    assert "Low read depth (<30x): base-level grading skipped" in res.verdict_notes
    assert "Unrotated chromosome" in res.verdict_notes

    # Custom min_depth propagates into the verdict_notes label
    res_custom = evaluate_verdict(
        junction_metrics=jm,
        physics_metrics=pm,
        motif_results=[],
        masked_bases=0,
        masked_pct=0.0,
        min_depth=25.0,
        evaluated_bases=5_000_000,
        consensus_error_bases=0,
    )
    assert res_custom.verdict == "Accept"
    assert "Low read depth (<25x): base-level grading skipped" in res_custom.verdict_notes


def test_verdict_low_depth_escalates_on_failed_plasmid_or_masking_or_size():
    """Low depth (<30x) must still escalate to Review on failed secondary contigs, >5% masking, or size anomaly."""
    jm, pm = _base_inputs(primary_depth=20.0)
    jm["plasmid_1"] = {
        "length": 50_000,
        "avg_depth": 15.0,
        "copy_number": 0.75,
        "spanning_score": 0.1,
        "status": "FAIL",
        "classification": "Misassembled Junction",
    }
    res = evaluate_verdict(
        junction_metrics=jm,
        physics_metrics=pm,
        motif_results=[],
        masked_bases=0,
        masked_pct=0.0,
        evaluated_bases=5_000_000,
        consensus_error_bases=0,
    )
    assert res.verdict == "Review"
    assert any("1 secondary contig(s) failed circularity" in n for n in res.verdict_notes)
    assert any("Low read depth (<30x): base-level grading skipped" in n for n in res.verdict_notes)

    # Clean plasmid but >5% masked at <30x depth -> Review
    jm2, pm2 = _base_inputs(primary_depth=20.0)
    res2 = evaluate_verdict(
        junction_metrics=jm2,
        physics_metrics=pm2,
        motif_results=[],
        masked_bases=300_000,
        masked_pct=6.0,
        evaluated_bases=4_700_000,
        consensus_error_bases=0,
    )
    assert res2.verdict == "Review"
    assert any("structurally masked (>5% limit)" in n for n in res2.verdict_notes)

    # Clean at <30x depth but >110% size anomaly -> Review
    jm3, pm3 = _base_inputs(primary_depth=20.0)
    res3 = evaluate_verdict(
        junction_metrics=jm3,
        physics_metrics=pm3,
        motif_results=[],
        masked_bases=0,
        masked_pct=0.0,
        genome_size=4_000_000,
        evaluated_bases=5_000_000,
        consensus_error_bases=0,
    )
    assert res3.verdict == "Review"
    assert any("Assembly size anomaly" in n for n in res3.verdict_notes)


def test_verdict_does_not_overwrite_consensus_errors_with_motif_sum():
    """Bug 1 regression: consensus_error_bases=2 must not be overwritten by motif sums."""
    jm, pm = _base_inputs()
    motifs = [
        {"motif": "AAAA/TTTT", "consensus_error_count": 3, "assigned_unique_sites": 20},
        {"motif": "CCCC/GGGG", "consensus_error_count": 3, "assigned_unique_sites": 20},
    ]
    res = evaluate_verdict(
        junction_metrics=jm,
        physics_metrics=pm,
        motif_results=motifs,
        masked_bases=0,
        masked_pct=0.0,
        evaluated_bases=5_000_000,
        discordant_bases=40,
        consensus_error_bases=2,
    )
    assert res.verdict == "Accept"
    assert res.consensus_error_bases == 2
    assert res.subconsensus_bias_bases == 38
    assert any("including <50% consensus errors" in n for n in res.info_notes)
    assert any("including <50% consensus errors" in n for n in res.verdict_notes)


def test_verdict_secondary_contig_mask_and_low_concord_triggers():
    """Bug 4 regression: secondary contig masking >5% and low-concordance blocks trigger Review."""
    jm, pm = _base_inputs()
    jm["plasmid_1"] = {
        "length": 100_000,
        "avg_depth": 80.0,
        "copy_number": 1.0,
        "spanning_score": 0.99,
        "status": "PASS",
        "classification": "Circular Plasmid",
    }
    contig_base = {
        "chr1": {"consensus_error_bases": 0, "consensus_errors_per_mb": 0.0, "masked_pct": 0.0},
        "plasmid_1": {
            "consensus_error_bases": 0,
            "consensus_errors_per_mb": 0.0,
            "masked_pct": 6.0,
            "low_concordance_blocks": [
                {"contig": "plasmid_1", "start": 100, "end": 1600, "length": 1500, "mean_concordance": 75.0}
            ],
        },
    }
    res = evaluate_verdict(
        junction_metrics=jm,
        physics_metrics=pm,
        motif_results=[],
        masked_bases=0,
        masked_pct=0.0,
        evaluated_bases=5_000_000,
        consensus_error_bases=0,
        contig_base_metrics=contig_base,
    )
    assert res.verdict == "Review"
    assert any("plasmid_1" in n for n in res.verdict_notes)


def test_verdict_dynamic_min_ori_length_and_fail_reasons():
    jm, _ = _base_inputs(primary_len=150_000)
    res = evaluate_verdict(
        junction_metrics=jm,
        physics_metrics={},
        motif_results=[],
        masked_bases=0,
        masked_pct=0.0,
        min_ori_length=250_000,
        evaluated_bases=150_000,
        consensus_error_bases=0,
    )
    assert res.verdict == "Accept"
    assert any("250 kb" in n for n in res.verdict_notes)

    # Incomplete assembly (<90% expected size) -> Fail
    res_inc = evaluate_verdict(
        junction_metrics=jm,
        physics_metrics={},
        motif_results=[],
        masked_bases=0,
        masked_pct=0.0,
        genome_size=500_000,
        evaluated_bases=150_000,
        consensus_error_bases=0,
    )
    assert res_inc.verdict == "Fail"
    assert "Incomplete assembly (<90% of expected genome size)" in res_inc.verdict_notes

    # Broken circular junction -> Fail
    jm_fail, pm_fail = _base_inputs(j_status="FAIL")
    res_jfail = evaluate_verdict(
        junction_metrics=jm_fail,
        physics_metrics=pm_fail,
        motif_results=[],
        masked_bases=0,
        masked_pct=0.0,
        evaluated_bases=5_000_000,
        consensus_error_bases=0,
    )
    assert res_jfail.verdict == "Fail"
    assert "Broken circular junction" in res_jfail.verdict_notes

    # Gross base discordance (>50 errors/Mb) -> Fail
    jm_gross, pm_gross = _base_inputs()
    res_gross = evaluate_verdict(
        junction_metrics=jm_gross,
        physics_metrics=pm_gross,
        motif_results=[],
        masked_bases=0,
        masked_pct=0.0,
        evaluated_bases=5_000_000,
        consensus_error_bases=300,
    )
    assert res_gross.verdict == "Fail"
    assert "Gross base discordance (>50 errors/Mb)" in res_gross.verdict_notes

    # Insufficient read depth (<5.0x) -> Fail
    jm_nodata, pm_nodata = _base_inputs(primary_depth=3.0, j_status="NO_DATA")
    res_nodata = evaluate_verdict(
        junction_metrics=jm_nodata,
        physics_metrics=pm_nodata,
        motif_results=[],
        masked_bases=0,
        masked_pct=0.0,
        evaluated_bases=5_000_000,
        consensus_error_bases=0,
    )
    assert res_nodata.verdict == "Fail"
    assert "Insufficient read depth (<5.0x)" in res_nodata.verdict_notes


def test_normalize_verdict_legacy_mapping():
    assert normalize_verdict("ACCEPT") == ("Accept", [])
    assert normalize_verdict("ACCEPT (WITH NOTES)") == ("Accept", [])
    assert normalize_verdict("ACCEPT WITH CAUTION") == ("Accept", [])
    assert normalize_verdict("ACCEPT WITH CAUTION (LOW DEPTH <30x)") == (
        "Accept",
        ["Low read depth (<30x): base-level grading skipped"],
    )
    assert normalize_verdict("REVIEW") == ("Review", [])
    assert normalize_verdict("REVIEW (SIZE ANOMALY)") == ("Review", ["Assembly size anomaly"])
    assert normalize_verdict("FAIL") == ("Fail", ["Broken circular junction"])
    assert normalize_verdict("FAIL (GROSS BASE DISCORDANCE)") == (
        "Fail",
        ["Gross base discordance (>50 errors/Mb)"],
    )
    assert normalize_verdict("FAIL (INCOMPLETE)") == (
        "Fail",
        ["Incomplete assembly (<90% of expected genome size)"],
    )
    assert normalize_verdict("INSUFFICIENT COVERAGE") == (
        "Fail",
        ["Insufficient read depth (<5.0x)"],
    )
