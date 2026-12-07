"""Replicate tally: signed ΔΔG per leg and the stronger / weaker / unchanged counts.

The targeted replicate campaign's deliverable (NEXT_STEPS.md, "Targeted replicate strategy"): how
much does the random seed move the dynamics? That is a *distribution*, not a verdict on any one
leg -- both runs of a pair are valid samples under different seeds, so ΔΔG carries a sign and no
run is a "failure". The tally is the input to deciding between more targeted replicates and a full
campaign.

`unchanged` is |ΔΔG| < 1.5, reusing the drift threshold the `clean` diagnostic already uses so the
two sit on one scale.

Reads run 1 from runs/<mol>/md/mmgbsa_summary.csv and run 2 from mmgbsa_replicates.csv -- a
replicate is never in the canonical summary.

    python3 code/replicate_tally.py
"""
import csv
import glob
import os

PAIRS = [("octinoxate", "orig_f12_dock1", "strong·clean"),
         ("octinoxate", "s2_esm2_control_dock6", "mid·clean"),
         ("octinoxate", "bg33_4_o3cof_dock1", "mid·clean"),
         ("octinoxate", "s3_esm2_f4_dock1", "strong·flagged"),
         ("octinoxate", "shuffle_control_o3cof_dock8", "weak·flagged"),
         ("oxybenzone", "ox2_orig_f8_dock4", "strong·clean"),
         ("oxybenzone", "bgox31_3_dock1", "strong·clean"),
         ("oxybenzone", "ox2_esm1_f8_o3cof", "mid·clean"),
         ("oxybenzone", "bgox31_4_o3cof_dock7", "weak·clean"),
         ("oxybenzone", "ox1_orig_f12_rf3cof_dock1", "weak·clean"),
         ("oxybenzone", "ox1_esm1_f8_o3cof", "mid·flagged"),
         ("oxybenzone", "ox1_esm1_control", "strong·clean (out of order)"),
         # Second batch (2026-10-21), chosen to reach 10% of the campaign's 230 original legs and to
         # correct the first batch's sampling skew: nine of those twelve were docked legs against a
         # 24% population share, and the rf3cof and o3pcof lanes had no replicate at all.
         ("octinoxate", "shuffle_control_esm0_rf3cof", "strong·clean"),
         ("octinoxate", "orig_f12", "mid·flagged"),
         ("octinoxate", "s2_esm2_control_o3pcof_dock8", "mid·flagged"),
         ("oxybenzone", "bgox31_5_rf3cof_dock1", "mid·clean"),
         ("oxybenzone", "ox1_esm1_f8_rf3cof", "mid·flagged"),
         ("oxybenzone", "ox2_shuffle_rf3cof_dock2", "weak·flagged"),
         ("oxybenzone", "ox2_orig_f8_rf3cof_dock7", "weak·clean"),
         ("oxybenzone", "ox2_orig_f8_o3pcof_dock1", "strong·flagged"),
         ("oxybenzone", "ox1_orig_f12_o3pcof_dock1", "weak·flagged"),
         ("oxybenzone", "ox2_shuffle", "weak·clean"),
         ("oxybenzone", "bgox31_4_o3cof_dock1", "mid·flagged"),
         # RACC batches 3-5 (2026-10-22 to 10-27): batch 3 was the "chosen by information
         # content" set, batch 4 its missing sides, batch 5 the tiered sweep of the remainder
         # (REPLICATES.md batch-3 rules, per-leg rationale in runs/folds_md/rep*_*.legs headers).
         # Batches 4-5 show as pending until their legs record.
         ("octinoxate", "s3_esm2_f4_o3pcof_dock1", "rep3"),
         ("octinoxate", "s3_esm2_f4_rf3cof_dock1", "rep3"),
         ("octinoxate", "s3_orig_f12", "rep3"),
         ("octinoxate", "orig_f12_rf3cof", "rep3"),
         ("octinoxate", "shuffle_control", "rep3"),
         ("oxybenzone", "ox2_shuffle_esm0_o3cof", "rep3"),
         ("oxybenzone", "ox2_esm1_f8_o3pcof_dock6", "rep3"),
         ("oxybenzone", "ox3_orig_f8", "rep3"),
         ("oxybenzone", "ox2_esm1_f8", "rep3"),
         ("oxybenzone", "ox2_shuffle_esm0", "rep3"),
         ("oxybenzone", "ox2_orig_f8", "rep3"),
         ("octinoxate", "s3_orig_f12_dock1", "rep4"),
         ("octinoxate", "shuffle_control_dock1", "rep4"),
         ("octinoxate", "s3_esm2_f4", "rep4"),
         ("octinoxate", "shuffle_control_esm0", "rep4"),
         ("octinoxate", "orig_f12_rf3cof_dock1", "rep4"),
         ("oxybenzone", "ox1_orig_f12_o3pcof", "rep4"),
         ("oxybenzone", "ox2_orig_f8_dock1", "rep4"),
         ("oxybenzone", "ox3_orig_f8_dock1", "rep4"),
         ("oxybenzone", "ox2_shuffle_esm0_dock1", "rep4"),
         ("oxybenzone", "bgox31_3_dock3", "rep4"),
         ("octinoxate", "bg33_4", "rep5 T1"),
         ("octinoxate", "bg33_4_dock6", "rep5 T1"),
         ("octinoxate", "bg33_4_dock1", "rep5 T1"),
         ("octinoxate", "s2_esm2_control", "rep5 T2"),
         ("octinoxate", "s2_esm2_control_dock1", "rep5 T2"),
         ("octinoxate", "s3_esm2_f4_dock6", "rep5 T3"),
         ("octinoxate", "shuffle_control_esm0_dock1", "rep5 T3"),
         ("octinoxate", "shuffle_control_esm0_dock9", "rep5 T3"),
         ("octinoxate", "bg33_3_dock1", "rep5 T3"),
         ("octinoxate", "bg33_3_dock6", "rep5 T3"),
         ("octinoxate", "bg33_2_dock1", "rep5 T3"),
         ("octinoxate", "bg33_1_dock1", "rep5 T3"),
         ("octinoxate", "bg33_1_dock2", "rep5 T5"),
         ("octinoxate", "bg33_2", "rep5 T5"),
         ("octinoxate", "bg33_3", "rep5 T5"),
         ("octinoxate", "bg33_2_dock4", "rep5 T5"),
         ("octinoxate", "orig_f12_dock5", "rep5 T5"),
         ("octinoxate", "s3_orig_f12_dock9", "rep5 T5"),
         ("octinoxate", "shuffle_control_dock9", "rep5 T5"),
         ("octinoxate", "shuffle_control_dock7", "rep5 T5"),
         ("octinoxate", "bg33_1", "rep5 T5"),
         ("oxybenzone", "ox1_esm1_f8", "rep5 T1"),
         ("oxybenzone", "ox1_orig_f12", "rep5 T1"),
         ("oxybenzone", "bgox31_3", "rep5 T1"),
         ("oxybenzone", "ox2_esm1_f8_dock1", "rep5 T2"),
         ("oxybenzone", "ox2_shuffle_dock1", "rep5 T2"),
         ("oxybenzone", "ox2_shuffle_dock4", "rep5 T4"),
         ("oxybenzone", "ox2_shuffle_esm0_dock9", "rep5 T3"),
         ("oxybenzone", "ox2_esm1_f8_dock3", "rep5 T3"),
         ("oxybenzone", "ox1_esm1_f8_dock1", "rep5 T3"),
         ("oxybenzone", "bgox31_2_dock1", "rep5 T4"),
         ("oxybenzone", "bgox31_4_dock6", "rep5 T4"),
         ("oxybenzone", "ox1_orig_f12_dock1", "rep5 T5"),
         ("oxybenzone", "ox1_orig_f12_dock4", "rep5 T5"),
         ("oxybenzone", "bgox31_5", "rep5 T5"),
         ("oxybenzone", "bgox31_5_dock1", "rep5 T5"),
         ("oxybenzone", "bgox31_5_dock2", "rep5 T5"),
         ("oxybenzone", "bgox31_2", "rep5 T5"),
         ("oxybenzone", "bgox31_2_dock6", "rep5 T5"),
         ("oxybenzone", "bgox31_4", "rep5 T5"),
         ("oxybenzone", "bgox31_4_dock1", "rep5 T5"),
         ("octinoxate", "s3_orig_f12_rf3cof_dock1", "rep6 T1"),
         ("octinoxate", "s3_esm2_f4_rf3cof_dock3", "rep6 T1"),
         ("octinoxate", "s2_esm2_control_rf3cof_dock1", "rep6 T3"),
         ("octinoxate", "s3_esm2_control", "rep6 T2"),
         ("octinoxate", "bg33_4_rf3cof_dock1", "rep6 T1"),
         ("octinoxate", "bg33_4_rf3cof_dock4", "rep6 T1"),
         ("octinoxate", "bg33_4_o3cof_dock7", "rep6 T3"),
         ("octinoxate", "s2_esm2_control_o3cof_dock1", "rep6 T3"),
         ("octinoxate", "s3_esm2_control_dock7", "rep6 T3"),
         ("octinoxate", "s2_esm2_control_rf3cof_dock4", "rep6 T3"),
         ("octinoxate", "bg33_1_o3cof", "rep6 T5"),
         ("oxybenzone", "ox2_esm1_control", "rep6 T2"),
         ("oxybenzone", "ox2_esm1_f8_o3cof_dock1", "rep6 T3"),
         ("oxybenzone", "ox2_esm1_f8_o3pcof_dock1", "rep6 T3"),
         ("oxybenzone", "ox1_orig_f12_o3pcof_dock4", "rep6 T3"),
         ("oxybenzone", "ox3_orig_control_dock6", "rep6 T4"),
         # Full sweep of the remaining unreplicated canonical legs (2026-10-27, user: "over 100 runs we
         # still need to replicate" -- 129 at the start, 59 oct / 70 oxy), on Young and racc
         # (racc batches are named "sweep R<n>"), no tiering.
         ("octinoxate", "bg33_1_o3cof_dock1", "sweep Y1"),
         ("octinoxate", "bg33_1_o3cof_dock6", "sweep Y1"),
         ("octinoxate", "bg33_1_rf3cof", "sweep Y2"),
         ("octinoxate", "bg33_1_rf3cof_dock1", "sweep Y2"),
         ("octinoxate", "bg33_1_rf3cof_dock8", "sweep Y3"),
         ("octinoxate", "bg33_2_o3cof", "sweep Y3"),
         ("octinoxate", "bg33_3_o3cof", "sweep R1"),
         ("octinoxate", "bg33_3_o3cof_dock1", "sweep R1"),
         ("octinoxate", "bg33_3_o3cof_dock6", "sweep R1"),
         ("octinoxate", "bg33_3_rf3cof", "sweep R1"),
         ("octinoxate", "bg33_3_rf3cof_dock1", "sweep R1"),
         ("octinoxate", "bg33_3_rf3cof_dock5", "sweep R1"),
         ("octinoxate", "bg33_4_o3cof", "sweep R1"),
         ("octinoxate", "bg33_2_o3cof_dock1", "sweep Y4"),
         ("octinoxate", "bg33_2_rf3cof", "sweep Y4"),
         ("octinoxate", "bg33_2_rf3cof_dock1", "sweep Y5"),
         ("octinoxate", "bg33_2_rf3cof_dock8", "sweep Y5"),
         ("octinoxate", "bg33_4_rf3cof", "sweep Y6"),
         ("octinoxate", "orig_control", "sweep Y6"),
         ("octinoxate", "orig_control_dock1", "sweep Y7"),
         ("octinoxate", "orig_f12_o3cof", "sweep Y7"),
         ("octinoxate", "orig_f12_o3cof_dock1", "sweep Y7"),
         ("octinoxate", "orig_f12_o3pcof", "sweep Y8"),
         ("octinoxate", "orig_f12_o3pcof_dock1", "sweep Y8"),
         ("octinoxate", "orig_f12_o3pcof_dock4", "sweep Y8"),
         ("octinoxate", "orig_f12_rf3cof_dock5", "sweep Y8"),
         ("octinoxate", "s2_esm2_control_o3cof", "sweep Y9"),
         ("oxybenzone", "bgox31_2_o3cof", "sweep R2"),
         ("oxybenzone", "bgox31_2_o3cof_dock1", "sweep R2"),
         ("oxybenzone", "bgox31_2_rf3cof", "sweep R2"),
         ("oxybenzone", "bgox31_2_rf3cof_dock1", "sweep R2"),
         ("oxybenzone", "bgox31_2_rf3cof_dock3", "sweep R3"),
         ("oxybenzone", "bgox31_3_o3cof", "sweep R3"),
         ("oxybenzone", "bgox31_3_o3cof_dock1", "sweep R3"),
         ("oxybenzone", "bgox31_3_o3cof_dock4", "sweep R3"),
         ("oxybenzone", "bgox31_3_rf3cof", "sweep R3"),
         ("oxybenzone", "bgox31_3_rf3cof_dock1", "sweep R3"),
         ("oxybenzone", "bgox31_4_o3cof", "sweep R4"),
         ("oxybenzone", "bgox31_4_rf3cof", "sweep R4"),
         ("oxybenzone", "bgox31_4_rf3cof_dock1", "sweep R4"),
         ("oxybenzone", "bgox31_4_rf3cof_dock3", "sweep R4"),
         ("oxybenzone", "bgox31_5_o3cof", "sweep R4"),
         ("oxybenzone", "bgox31_5_o3cof_dock1", "sweep R4"),
         ("oxybenzone", "bgox31_5_o3cof_dock7", "sweep R4"),
         ("octinoxate", "s2_esm2_control_o3cof_dock5", "sweep Y10"),
         ("octinoxate", "s2_esm2_control_o3pcof", "sweep Y10"),
         ("octinoxate", "s2_esm2_control_o3pcof_dock1", "sweep Y10"),
         ("octinoxate", "s2_esm2_control_rf3cof", "sweep Y10"),
         ("octinoxate", "s3_esm2_control_dock1", "sweep Y11"),
         ("octinoxate", "s3_esm2_f4_o3cof", "sweep Y11"),
         ("octinoxate", "s3_esm2_f4_o3cof_dock1", "sweep Y11"),
         ("octinoxate", "s3_esm2_f4_o3cof_dock8", "sweep Y11"),
         ("octinoxate", "s3_esm2_f4_o3pcof", "sweep Y12"),
         ("octinoxate", "s3_esm2_f4_o3pcof_dock6", "sweep Y12"),
         ("octinoxate", "s3_esm2_f4_rf3cof", "sweep Y12"),
         ("octinoxate", "s3_orig_control", "sweep Y12"),
         ("octinoxate", "s3_orig_control_dock1", "sweep Y13"),
         ("octinoxate", "s3_orig_control_dock9", "sweep Y13"),
         ("octinoxate", "s3_orig_f12_o3cof", "sweep Y13"),
         ("octinoxate", "s3_orig_f12_o3cof_dock1", "sweep Y13"),
         ("octinoxate", "s3_orig_f12_o3cof_dock6", "sweep Y14"),
         ("octinoxate", "s3_orig_f12_o3pcof", "sweep Y14"),
         ("octinoxate", "s3_orig_f12_o3pcof_dock1", "sweep Y14"),
         ("octinoxate", "s3_orig_f12_o3pcof_dock9", "sweep Y14"),
         ("octinoxate", "s3_orig_f12_rf3cof", "sweep Y15"),
         ("octinoxate", "s3_orig_f12_rf3cof_dock5", "sweep Y15"),
         ("octinoxate", "shuffle_control_esm0_o3cof", "sweep Y15"),
         ("octinoxate", "shuffle_control_esm0_o3cof_dock1", "sweep Y15"),
         ("octinoxate", "shuffle_control_esm0_o3cof_dock3", "sweep Y16"),
         ("octinoxate", "shuffle_control_esm0_rf3cof_dock1", "sweep Y16"),
         ("octinoxate", "shuffle_control_esm0_rf3cof_dock3", "sweep Y16"),
         ("octinoxate", "shuffle_control_o3cof", "sweep Y16"),
         ("octinoxate", "shuffle_control_o3cof_dock1", "sweep Y17"),
         ("octinoxate", "shuffle_control_rf3cof", "sweep Y17"),
         ("octinoxate", "shuffle_control_rf3cof_dock1", "sweep Y17"),
         ("octinoxate", "shuffle_control_rf3cof_dock7", "sweep Y17"),
         ("oxybenzone", "bgox31_5_rf3cof", "sweep Y19"),
         ("oxybenzone", "bgox31_5_rf3cof_dock8", "sweep Y19"),
         ("oxybenzone", "ox1_esm1_control_dock1", "sweep Y19"),
         ("oxybenzone", "ox1_esm1_control_dock4", "sweep Y19"),
         ("oxybenzone", "ox1_esm1_f8_o3cof_dock1", "sweep Y20"),
         ("oxybenzone", "ox1_esm1_f8_o3cof_dock2", "sweep Y20"),
         ("oxybenzone", "ox1_esm1_f8_o3pcof", "sweep Y20"),
         ("oxybenzone", "ox1_esm1_f8_o3pcof_dock1", "sweep Y20"),
         ("oxybenzone", "ox1_esm1_f8_o3pcof_dock8", "sweep Y21"),
         ("oxybenzone", "ox1_esm1_f8_rf3cof_dock1", "sweep Y21"),
         ("oxybenzone", "ox1_esm1_f8_rf3cof_dock4", "sweep Y21"),
         ("oxybenzone", "ox1_orig_control", "sweep Y21"),
         ("oxybenzone", "ox1_orig_control_dock1", "sweep Y22"),
         ("oxybenzone", "ox1_orig_control_dock6", "sweep Y22"),
         ("oxybenzone", "ox1_orig_f12_o3cof", "sweep Y22"),
         ("oxybenzone", "ox1_orig_f12_o3cof_dock1", "sweep Y22"),
         ("oxybenzone", "ox1_orig_f12_o3cof_dock4", "sweep Y23"),
         ("oxybenzone", "ox1_orig_f12_rf3cof", "sweep Y23"),
         ("oxybenzone", "ox2_esm1_control_dock1", "sweep Y23"),
         ("oxybenzone", "ox2_esm1_control_dock9", "sweep Y23"),
         ("oxybenzone", "ox2_esm1_f8_o3cof_dock3", "sweep Y24"),
         ("oxybenzone", "ox2_esm1_f8_o3pcof", "sweep Y24"),
         ("oxybenzone", "ox2_esm1_f8_rf3cof", "sweep Y24"),
         ("oxybenzone", "ox2_esm1_f8_rf3cof_dock1", "sweep Y24"),
         ("oxybenzone", "ox2_esm1_f8_rf3cof_dock5", "sweep Y25"),
         ("oxybenzone", "ox2_orig_control", "sweep Y25"),
         ("oxybenzone", "ox2_orig_control_dock1", "sweep Y25"),
         ("oxybenzone", "ox2_orig_control_dock9", "sweep Y25"),
         ("oxybenzone", "ox2_orig_f8_o3cof", "sweep Y26"),
         ("oxybenzone", "ox2_orig_f8_o3cof_dock1", "sweep Y26"),
         ("oxybenzone", "ox2_orig_f8_o3cof_dock2", "sweep Y26"),
         ("oxybenzone", "ox2_orig_f8_o3pcof", "sweep Y26"),
         ("oxybenzone", "ox2_orig_f8_o3pcof_dock5", "sweep Y27"),
         ("oxybenzone", "ox2_orig_f8_rf3cof", "sweep Y27"),
         ("oxybenzone", "ox2_orig_f8_rf3cof_dock1", "sweep Y27"),
         ("oxybenzone", "ox2_shuffle_esm0_o3cof_dock1", "sweep Y27"),
         ("oxybenzone", "ox2_shuffle_esm0_o3cof_dock6", "sweep Y28"),
         ("oxybenzone", "ox2_shuffle_esm0_rf3cof", "sweep Y28"),
         ("oxybenzone", "ox2_shuffle_esm0_rf3cof_dock1", "sweep Y28"),
         ("oxybenzone", "ox2_shuffle_o3cof", "sweep Y28"),
         ("oxybenzone", "ox2_shuffle_o3cof_dock1", "sweep Y29"),
         ("oxybenzone", "ox2_shuffle_rf3cof", "sweep Y29"),
         ("oxybenzone", "ox2_shuffle_rf3cof_dock1", "sweep Y29"),
         ("oxybenzone", "ox3_orig_control", "sweep Y29"),
         ("oxybenzone", "ox3_orig_control_dock1", "sweep Y30"),
         ("oxybenzone", "ox3_orig_f8_o3cof", "sweep Y30"),
         ("oxybenzone", "ox3_orig_f8_o3cof_dock1", "sweep Y30"),
         ("oxybenzone", "ox3_orig_f8_o3cof_dock4", "sweep Y30"),
         ("oxybenzone", "ox3_orig_f8_o3pcof", "sweep Y31"),
         ("oxybenzone", "ox3_orig_f8_o3pcof_dock1", "sweep Y31"),
         ("oxybenzone", "ox3_orig_f8_rf3cof", "sweep Y31"),
         ("oxybenzone", "ox3_orig_f8_rf3cof_dock1", "sweep Y31"),
         ("oxybenzone", "ox3_orig_f8_rf3cof_dock8", "sweep Y32")]
UNCHANGED = 1.5
# Third runs, for the two legs whose first two runs disagreed most -- a pair cannot say which of its
# two values is the outlier, and these two carry the campaign's largest ddG (+10.71 and +16.16).
# They extend an existing PAIRS row rather than adding one: same cell, a third sample of it.
# shuffle_control_dock7 joined 2026-10-27: r2 (Young) moved -16.35 from run 1 (racc), the pair max.
THIRD = {"orig_f12_dock1", "ox1_esm1_control", "shuffle_control_dock7"}


def dg(mol, struct, fname):
    p = f"runs/{mol}/md/{fname}"
    if not os.path.exists(p):
        return None
    for r in csv.DictReader(open(p)):
        # skip every window, leading and trailing alike: a last_<ns>ns row is a convergence
        # diagnostic (md_window_modal.sh MODE=trailing) and would be read as the whole run here
        if r["structure"] == struct and not r["leg"].startswith(("first_", "last_")):
            return float(r["dg_bind"])
    # Fallback for the BoltzGen legs run 1: their whole-run dG was never appended to the canonical
    # summary -- cofold_tables.py reads each leg's own FINAL_RESULTS_MMPBSA.dat in place, so do
    # the same (prod row only; window reads are not needed for run 1).
    if fname == "mmgbsa_summary.csv":
        BG = os.path.expanduser("~/python_mac/boltzgen_local/md")
        blk = None
        for root in (f"runs/{mol}/md", BG):
            hits = glob.glob(f"{root}/{struct}/prod_*/mmgbsa/FINAL_RESULTS_MMPBSA.dat")
            if hits:
                blk = open(hits[0]).read().split("Differences")[-1]
                break
        if blk is not None:
            for l in blk.split("\n"):
                if l.startswith("DELTA TOTAL"):
                    return float(l.split()[2])
    return None


def trailing(mol, leg, ns=10):
    """The leg's trailing-window dG, or None. Written by code/trailing_windows.py, deliberately
    NOT in any csv -- see that script and collect_mmgbsa_rows.py's skip of last_<ns>ns."""
    import glob
    BG = os.path.expanduser("~/python_mac/boltzgen_local/md")
    for root in (f"runs/{mol}/md", BG):
        hits = glob.glob(f"{root}/{leg}/last_{ns}ns/mmgbsa/FINAL_RESULTS_MMPBSA.dat")
        if hits:
            body = open(hits[0]).read().split("Differences")[1]
            return float(next(x for x in body.split("\n")
                              if x.startswith("DELTA TOTAL")).split()[2])
    return None


def trailing_report(ns=10):
    """Headline ddG against back-half ddG, per pair.

    Every window in this project is a LEADING cumulative mean, so a leg that settles late has its
    weak early half averaged into the whole-run value. This asks how much of each pair's ddG
    survives when both runs are compared over their last <ns> ns instead. It is a diagnostic, not a
    replacement: the whole-run value remains the leg's result.
    """
    print(f"{'leg':30s} {'run1':>7s} {'r1 last':>8s} {'run2':>7s} {'r2 last':>8s} "
          f"{'ddG':>8s} {'ddG late':>9s} {'shift':>7s}")
    rows = []
    for mol, struct, _cell in PAIRS:
        a = dg(mol, struct, "mmgbsa_summary.csv")
        b = dg(mol, struct + "_r2", "mmgbsa_replicates.csv")
        la, lb = trailing(mol, struct, ns), trailing(mol, struct + "_r2", ns)
        if None in (a, b, la, lb):
            continue
        d, dl = b - a, lb - la
        rows.append((struct, d, dl))
        print(f"{struct:30s} {a:7.2f} {la:8.2f} {b:7.2f} {lb:8.2f} "
              f"{d:+8.2f} {dl:+9.2f} {abs(dl) - abs(d):+7.2f}")
    if rows:
        grew = sum(1 for _s, d, dl in rows if abs(dl) > abs(d))
        print(f"\n{len(rows)} pairs with both trailing windows   "
              f"|ddG| grows on the back half in {grew}, shrinks in {len(rows) - grew}")
        # The PAIRED shift is the statistic here, not two independent medians: each leg is its own
        # control, and the median of |ddG| whole against the median of |ddG| late compares different
        # legs at the median position (they came out 5.20 and 3.56 on a set that grows in 11 of 13,
        # which reads backwards). Quote the per-leg shift.
        sh = sorted(abs(dl) - abs(d) for _s, d, dl in rows)
        print(f"median shift in |ddG| {sh[len(sh) // 2]:+.2f}   range {sh[0]:+.2f} to {sh[-1]:+.2f}")


def main():
    print(f"{'cell':32s} {'leg':30s} {'run1':>8s} {'run2':>8s} {'ddG':>8s}  {'run3':>8s}  verdict")
    tally = {"stronger": 0, "weaker": 0, "unchanged": 0}
    diffs, done, triples = [], 0, []
    for mol, struct, cell in PAIRS:
        a = dg(mol, struct, "mmgbsa_summary.csv")
        b = dg(mol, struct + "_r2", "mmgbsa_replicates.csv")
        c = dg(mol, struct + "_r3", "mmgbsa_replicates.csv") if struct in THIRD else None
        third = f"{c:8.2f}" if c is not None else ("pending" if struct in THIRD else "")
        if a is None or b is None:
            shown = "--" if a is None else f"{a:8.2f}"
            print(f"{cell:32s} {struct:30s} {shown:>8} {'--':>8} {'--':>8}  {third:>8}  pending")
            continue
        d = b - a
        v = "unchanged" if abs(d) < UNCHANGED else ("stronger" if d < 0 else "weaker")
        tally[v] += 1
        diffs.append(abs(d))
        done += 1
        if c is not None:
            triples.append((struct, [a, b, c]))
        print(f"{cell:32s} {struct:30s} {a:8.2f} {b:8.2f} {d:+8.2f}  {third:>8}  {v}")
    print(f"\n{done}/{len(PAIRS)} complete   stronger {tally['stronger']}   "
          f"weaker {tally['weaker']}   unchanged {tally['unchanged']}   "
          f"(unchanged = |ddG| < {UNCHANGED})")
    if diffs:
        s = sorted(diffs)
        med = s[len(s) // 2] if len(s) % 2 else (s[len(s) // 2 - 1] + s[len(s) // 2]) / 2
        print(f"median |ddG| {med:.2f}   range {min(s):.2f}-{max(s):.2f}")
    # A pair cannot say which of its two values is the outlier; a triple can bracket the leg. Quote
    # the full spread (max - min over the three runs), not a mean, because the question is how far
    # the seed moves one leg rather than where its centre lies.
    for struct, runs in triples:
        print(f"triple  {struct:30s} " + " ".join(f"{r:8.2f}" for r in runs)
              + f"   spread {max(runs) - min(runs):.2f}")


def unreplicated():
    """The full sweep's to-do list: canonical whole-run legs with no PAIRS entry, with true particle
    counts (system.xml lists each particle twice) for batch sizing. `staged` = an <leg>_r2 dir
    already exists, i.e. it is queued somewhere and must not be picked again."""
    bg = os.path.expanduser("~/python_mac/boltzgen_local/md")
    have = {(m, s) for m, s, _ in PAIRS}
    print(f"{'mol':11s} {'structure':36s} {'run1 leg':14s} {'particles':>9s}  staged")
    n = 0
    for mol in ("octinoxate", "oxybenzone"):
        canon = {}
        for r in csv.DictReader(open(f"runs/{mol}/md/mmgbsa_summary.csv")):
            if r["leg"] in ("prod_20ns", "prod_L1_modal"):
                canon.setdefault(r["structure"], r["leg"])
        for s, leg in sorted(canon.items()):
            if (mol, s) in have:
                continue
            d = next(p for p in (f"runs/{mol}/md/{s}", f"{bg}/{s}") if os.path.isdir(p))
            with open(f"{d}/system/system.xml") as fh:
                parts = sum(1 for l in fh if l.lstrip().startswith("<Particle ")) // 2
            staged = os.path.isdir(f"runs/{mol}/md/{s}_r2")
            print(f"{mol:11s} {s:36s} {leg:14s} {parts:9d}  {'yes' if staged else ''}")
            n += 1
    print(f"\n{n} unreplicated canonical legs")


def plot(out="runs/folds_md/replicate_ddG_histogram.png"):
    """The signed-ddG histogram over every complete pair, plus the run 1 and run 2 dG distributions
    on identical bins and axes -- the seed moves individual legs, and the lower two panels show
    whether it moves the population. Needs matplotlib, so run with .venv/bin/python."""
    import statistics as st
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pairs = [(a, b) for a, b in ((dg(m, s, "mmgbsa_summary.csv"),
                                  dg(m, s + "_r2", "mmgbsa_replicates.csv")) for m, s, _ in PAIRS)
             if a is not None and b is not None]
    r1, r2 = [a for a, _ in pairs], [b for _, b in pairs]
    d = [b - a for a, b in pairs]
    n = {"stronger": sum(x <= -UNCHANGED for x in d), "weaker": sum(x >= UNCHANGED for x in d)}
    n["unchanged"] = len(d) - n["stronger"] - n["weaker"]
    ink, muted, grid = "#1f1f1f", "#6b6b6b", "#e3e3e3"
    col = {"stronger": "#2a78d6", "unchanged": "#a8a39e", "weaker": "#e24a4a"}
    fig = plt.figure(figsize=(10.5, 9.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], hspace=0.3, wspace=0.12)
    ax = fig.add_subplot(gs[0, :])
    lo, hi = int(min(d)) - 2, int(max(d)) + 2
    for c in range(lo, hi + 1):   # 1 kcal/mol bins centred on integers: the grey trio is |ddG| < 1.5
        k = sum(c - 0.5 <= x < c + 0.5 for x in d)
        if k:
            v = "unchanged" if abs(c) < UNCHANGED else ("stronger" if c < 0 else "weaker")
            ax.bar(c, k, width=0.86, color=col[v])
    ax.axvline(0, color=muted, lw=1, ymin=0.97)
    ax.set_xlabel("signed ΔΔG, replicate - run 1 (kcal/mol)", color=ink)
    ax.set_ylabel("legs", color=ink)
    ax.set_title("Replicate MM/GBSA dG: run 2 vs run 1, all complete campaign pairs", color=ink)
    # Run 1 and run 2 on one bin grid and one y-scale, so the two shapes compare by eye.
    blo, bhi = int(min(r1 + r2)) - 2, int(max(r1 + r2)) + 2
    bins = [blo + 2 * i for i in range((bhi - blo) // 2 + 2)]
    ymax = max(max(sum(e <= x < e + 2 for x in r) for e in bins) for r in (r1, r2)) + 1
    for j, (r, name) in enumerate(((r1, "run 1"), (r2, "run 2"))):
        a2 = fig.add_subplot(gs[1, j])
        a2.hist(r, bins=bins, color="#5b6b7f", rwidth=0.86)
        a2.set_ylim(0, ymax)
        a2.set_xlim(bins[0], bins[-1])
        a2.set_title(f"{name} whole-run dG (n = {len(r)})", color=ink, fontsize=11)
        a2.set_xlabel("dG bind (kcal/mol)", color=ink)
        if j == 0:
            a2.set_ylabel("legs", color=ink)
        else:
            a2.tick_params(labelleft=False)
        a2.text(0.02, 0.97, f"mean {st.mean(r):.2f}\nmedian {st.median(r):.2f}\nSD {st.stdev(r):.2f}",
                transform=a2.transAxes, va="top", color=muted, fontsize=9)
    for a in fig.axes:
        a.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))   # counts of legs
        a.grid(axis="y", color=grid, lw=0.8)
        a.set_axisbelow(True)
        for s in ("top", "right", "left"):
            a.spines[s].set_visible(False)
        a.spines["bottom"].set_color(muted)
        a.tick_params(colors=muted, length=0)
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}: {len(d)} pairs; run 1 mean {st.mean(r1):.2f} SD {st.stdev(r1):.2f}, "
          f"run 2 mean {st.mean(r2):.2f} SD {st.stdev(r2):.2f}, mean ddG {st.mean(d):+.2f}")


def plot_meanbe(out="runs/folds_md/replicate_ddG_vs_meanBE.png"):
    """Signed ddG and |ddG| against the mean of the two runs' dG, one point per complete pair,
    coloured by molecule, each with a least-squares line and Pearson r. x is the mean rather than
    run 1 because run 1 sits inside the delta (Oldham): ddG against run 1 alone correlates
    negatively by construction. Needs matplotlib, so run with .venv/bin/python."""
    import statistics as st
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pts = [(m, (a + b) / 2, b - a) for m, a, b in ((m, dg(m, s, "mmgbsa_summary.csv"),
                                                    dg(m, s + "_r2", "mmgbsa_replicates.csv"))
                                                   for m, s, _ in PAIRS)
           if a is not None and b is not None]
    ink, muted, grid = "#1f1f1f", "#6b6b6b", "#e3e3e3"
    col = {"octinoxate": "#1f8a3a", "oxybenzone": "#2a78d6"}
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.6))
    x = [p[1] for p in pts]
    for ax, ys, title, ylab in ((axes[0], [p[2] for p in pts], "Direction: run 2 - run 1",
                                 "signed ΔΔG (kcal/mol)"),
                                (axes[1], [abs(p[2]) for p in pts],
                                 "Magnitude: how far apart the two runs land", "|ddG| (kcal/mol)")):
        for mol in col:
            ax.scatter([p[1] for p in pts if p[0] == mol],
                       [y for p, y in zip(pts, ys) if p[0] == mol],
                       s=34, color=col[mol], edgecolor="white", linewidth=0.8, label=mol, zorder=3)
        slope, icpt = st.linear_regression(x, ys)
        xs = [min(x) - 0.5, max(x) + 0.5]
        ax.plot(xs, [slope * v + icpt for v in xs], color=muted, lw=1.6, zorder=2)
        if ax is axes[0]:
            ax.axhline(0, color=muted, lw=1, zorder=1)
        ax.text(0.04, 0.95, f"r = {st.correlation(x, ys):+.2f}", transform=ax.transAxes,
                va="top", color=ink, fontsize=12, fontweight="bold")
        ax.set_title(title, color=ink)
        ax.set_xlabel("mean of run 1 and run 2 dG (kcal/mol)", color=ink)
        ax.set_ylabel(ylab, color=ink)
        ax.grid(color=grid, lw=0.8)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.spines["bottom"].set_color(muted)
        ax.spines["left"].set_color(muted)
        ax.tick_params(colors=muted, length=0)
    axes[0].legend(loc="lower left", bbox_to_anchor=(-0.12, 1.08), frameon=False, labelcolor=ink)
    fig.text(0.08, -0.02, f"n = {len(pts)}/{len(PAIRS)} complete pairs    x = mean of the two runs "
             f"(Oldham correction: run 1 alone is inside the delta)", color=muted, fontsize=9)
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"wrote {out}: {len(pts)} pairs; r(signed) {st.correlation(x, [p[2] for p in pts]):+.2f}, "
          f"r(|ddG|) {st.correlation(x, [abs(p[2]) for p in pts]):+.2f}")


def write_csv(out):
    """One row per PAIRS entry: run 1, run 2, signed ddG, verdict and run 3 where one exists."""
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["molecule", "structure", "cell", "run1_dg", "run2_dg", "ddg", "verdict", "run3_dg"])
        for mol, struct, cell in PAIRS:
            a = dg(mol, struct, "mmgbsa_summary.csv")
            b = dg(mol, struct + "_r2", "mmgbsa_replicates.csv")
            c = dg(mol, struct + "_r3", "mmgbsa_replicates.csv") if struct in THIRD else None
            d = None if None in (a, b) else round(b - a, 2)
            v = "" if d is None else ("unchanged" if abs(d) < UNCHANGED else ("stronger" if d < 0 else "weaker"))
            w.writerow([mol, struct, cell, a, b, d, v, c])
    print(f"wrote {out}")


if __name__ == "__main__":
    import sys
    # --outdir DIR redirects --plot / --meanbe / --csv output (default runs/folds_md, as before)
    outdir = sys.argv[sys.argv.index("--outdir") + 1] if "--outdir" in sys.argv else "runs/folds_md"
    if "--unreplicated" in sys.argv:
        unreplicated()
    elif "--plot" in sys.argv:
        plot(f"{outdir}/replicate_ddG_histogram.png")
    elif "--meanbe" in sys.argv:
        plot_meanbe(f"{outdir}/replicate_ddG_vs_meanBE.png")
    elif "--csv" in sys.argv:
        write_csv(f"{outdir}/replicate_ddG_pairs.csv")
    else:
        main()
