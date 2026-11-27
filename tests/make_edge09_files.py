"""Build the CANDIDATE ticket 09 edge-case fixtures in tests/test-files/edge09/ (stdlib only, deterministic).

Reuses the synthetic 300 bp chr20 reference tests/test-files/ref.fa (NOT GRCh38). Each case directory holds
truth.vcf, query.vcf and confident.bed. expected_hand.tsv holds the hand-worked hap.py counts and the hand-worked
rule 1 outcome; they were written BEFORE hap.py was run on these files (bio-tdd: expected values must not come from
the tool under test) and are kept unchanged after the observation, so disagreements stay visible. Nothing here is
signed off; see docs/scoping/2026-11-27-ticket-09-proposal.md.

Positions are 1-based VCF POS. Indels are checked to be neither left- nor right-shiftable on this reference, so
hap.py's left-shift preprocessing cannot move them.
"""

from pathlib import Path

HERE = Path(__file__).parent / "test-files"
OUT = HERE / "edge09"
seq = "".join(HERE.joinpath("ref.fa").read_text().split("\n")[1:])
LEN = len(seq)
assert LEN == 300


def b(pos: int, n: int = 1) -> str:
    return seq[pos - 1 : pos - 1 + n]


def alt(pos: int, k: int = 0) -> str:
    return [x for x in "ACGT" if x != b(pos)][k]


def snv(pos: int, gt: str = "0/1", flt: str = "PASS") -> tuple:
    return (pos, b(pos), alt(pos), flt, (gt,))


def dele(pos: int, k: int, gt: str = "0/1", flt: str = "PASS") -> tuple:
    """Delete k bases after the anchor at pos; asserts the deletion cannot be shifted."""
    assert b(pos) != b(pos + k), f"deletion at {pos} is left-shiftable"
    assert b(pos + 1) != b(pos + k + 1), f"deletion at {pos} is right-shiftable"
    return (pos, b(pos, k + 1), b(pos), flt, (gt,))


def ins(pos: int, s: str, gt: str = "0/1", flt: str = "PASS") -> tuple:
    """Insert s after the anchor at pos; asserts the insertion cannot be shifted."""
    assert b(pos) != s[-1], f"insertion at {pos} is left-shiftable"
    assert b(pos + 1) != s[0], f"insertion at {pos} is right-shiftable"
    return (pos, b(pos), b(pos) + s, flt, (gt,))


def rec(pos: int, ref: str, alts: str, gt: str = "0/1", flt: str = "PASS") -> tuple:
    assert ref == b(pos, len(ref)), f"REF {ref} does not match the reference at {pos}"
    return (pos, ref, alts, flt, (gt,))


def header(samples: tuple[str, ...]) -> str:
    return (
        '##fileformat=VCFv4.2\n##FILTER=<ID=LowQual,Description="low">\n'
        f"##contig=<ID=chr20,length={LEN}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n"
    )


def write_vcf(path: Path, samples: tuple[str, ...], rows: list[tuple]) -> None:
    lines = [header(samples)]
    for pos, ref, alts, flt, gts in sorted(rows, key=lambda r: r[0]):  # stable: duplicates keep their order
        assert len(gts) == len(samples)
        lines.append(f"chr20\t{pos}\t.\t{ref}\t{alts}\t50\t{flt}\t.\tGT\t" + "\t".join(gts) + "\n")
    path.write_text("".join(lines))


CASES: dict[str, dict] = {}


def case(name: str, truth: list, query: list, bed=(0, 250), qsamples=("QUERY",)) -> None:
    CASES[name] = {"truth": truth, "query": query, "bed": bed, "qsamples": qsamples}


F = [snv(20), snv(200)]  # flanking simple SNVs (TP in every case that uses them); region [19, 200)

# 1 multi-allelic 1/2 with two SNV alts at 50 (A > C,G)
case("c01a_hetalt_snv", F + [rec(50, "A", "C,G", "1/2")], F + [rec(50, "A", "C,G", "1/2")])
case("c01b_hetalt_snv_query_het", F + [rec(50, "A", "C,G", "1/2")], F + [rec(50, "A", "C", "0/1")])
# 2 mixed SNV plus deletion at 50: REF AT, ALT A (del T) and CT (A>C)
case("c02_hetalt_mixed", F + [rec(50, "AT", "A,CT", "1/2")], F + [rec(50, "AT", "A,CT", "1/2")])
# 3a MNP at 60-61 (AC > CA); 3b complex at 60-62 (ACT > GT: A>G plus deletion of C, or deletion of A plus C>G)
case("c03a_mnp", F + [rec(60, "AC", "CA")], F + [rec(60, "AC", "CA")])
case("c03b_complex", F + [rec(60, "ACT", "GT")], F + [rec(60, "ACT", "GT")])
# 4 phased genotypes; 120 and 125 are in trans in truth and in cis in the query
case(
    "c04_phased",
    [snv(30, "0|1"), snv(60, "0|1"), snv(90, "1|1"), snv(120, "0|1"), snv(125, "1|0")],
    [snv(30, "1|0"), snv(60, "0/1"), snv(90, "1/1"), snv(120, "0|1"), snv(125, "0|1")],
)
# 5a missing GT: truth ./. at 50 (query calls it 0/1), query ./. at 150 (no truth)
case("c05a_missing_gt", F + [snv(50, "./.")], F + [snv(50), snv(150, "./.")])
# 5b half-calls: truth ./1 at 50 (query 0/1), query ./1 at 150 (no truth)
case("c05b_half_call", F + [snv(50, "./1")], F + [snv(50), snv(150, "./1")])
# 6 0/0: truth 0/0 at 50 (query 0/1), query 0/0 at 150 (no truth)
case("c06_homref", F + [snv(50, "0/0")], F + [snv(50), snv(150, "0/0")])
# 7 duplicates: identical 0/1 SNV line twice at 50
case("c07a_dup_truth", F + [snv(50), snv(50)], F + [snv(50)])
case("c07b_dup_query", F + [snv(50)], F + [snv(50), snv(50)])
# 8 spanning deletion: del at 151 (CATG > C, removes 152-154) 0/1, then 153 T > C,* 1/2
case(
    "c08_star",
    F + [dele(151, 3), rec(153, "T", f"{alt(153)},*", "1/2")],
    F + [dele(151, 3), rec(153, "T", f"{alt(153)},*", "1/2")],
)
# 9 two query samples: QUERY (first) matches truth, OTHER (second) is 1/1 at 50
case(
    "c09_multisample_query",
    F + [snv(50)],
    [(p, r, a, f, (g, g2)) for (p, r, a, f, (g,)), g2 in zip(sorted(F + [snv(50)]), ("0/1", "1/1", "0/1"))],
    qsamples=("QUERY", "OTHER"),
)
# 10a truth FILTER '.' at 50 and LowQual at 80, query all PASS; 10b the same filters on the query side
case("c10a_truth_filters", F + [snv(50, flt="."), snv(80, flt="LowQual")], F + [snv(50), snv(80)])
case("c10b_query_filters", F + [snv(50), snv(80)], F + [snv(50, flt="."), snv(80, flt="LowQual")])
# 11 region edges, confident BED chr20 30 250 = positions 31-250 (region end 250 is the last base inside)
EDGE_BED = (30, 250)
D_START = dele(30, 1)  # TC > T: anchor 30 outside, deleted base 31 inside
D_END = dele(246, 6)  # GAAATAA > G: anchor 246, deletes 247-252, crosses the region end (250)
case(
    "c11a_edges_truth_both",
    [snv(20), snv(100), D_START, snv(250), snv(251)],
    [snv(20), snv(100), D_START, snv(250), snv(251)],
    bed=EDGE_BED,
)
case("c11b_cross_end_both", [snv(100), D_END], [snv(100), D_END], bed=EDGE_BED)
W = [snv(20), snv(100), snv(280)]  # truth window [19, 280), so the region is the whole BED interval [30, 250)
case("c11c_edges_query_only", W, [snv(100), D_START, snv(250), snv(251)], bed=EDGE_BED)
case("c11d_cross_end_query_only", W, [snv(100), D_END], bed=EDGE_BED)

# Follow-up cases, added after the first observation round (their hand values were written before their own
# hap.py run, but cases 8b, 8c and 9b use what round 1 showed; see the proposal document).
STAR = rec(153, "T", f"{alt(153)},*", "1/2")
case("c08b_star_query_only", F + [dele(151, 3), snv(153)], F + [dele(151, 3), STAR])
case("c08c_star_truth_only", F + [dele(151, 3), STAR], F + [dele(151, 3), snv(153)])
case(
    "c09b_multisample_query_swapped",
    F + [snv(50)],
    [(p, r, a, f, (g2, g)) for (p, r, a, f, (g,)), g2 in zip(sorted(F + [snv(50)]), ("0/1", "1/1", "0/1"))],
    qsamples=("OTHER", "QUERY"),
)
# insertion after the anchor at 30 (outside; next base 31 inside) and after the anchor at 250 (last base inside)
case("c11e_ins_before_start", [snv(20), ins(30, "G"), snv(100)], [snv(20), ins(30, "G"), snv(100)], bed=EDGE_BED)
case("c11f_ins_at_end", [snv(100), ins(250, "C"), snv(280)], [snv(100), ins(250, "C"), snv(280)], bed=EDGE_BED)


# Round 3 (2026-11-27, ticket 09 review follow-up): the commonest real multi-allelic class (1/2 with two indel
# alleles, 21 of the 23 multi-allelic region records of the real slice), an unphased 1/1 indel, and a deletion with
# only its anchor base inside the region end. Hand values below were written before any hap.py run on these cases.
case("c12a_hetalt_two_deletions", F + [rec(59, "TAC", "T,TA", "1/2")], F + [rec(59, "TAC", "T,TA", "1/2")])
case("c12b_hetalt_del_and_ins", F + [rec(58, "AT", "A,ATC", "1/2")], F + [rec(58, "AT", "A,ATC", "1/2")])
case("c12c_unphased_homalt_indel", F + [dele(60, 1, "1/1")], F + [dele(60, 1, "1/1")])
case("c12d_anchor_only_at_end", [snv(20), dele(250, 3)], [snv(20), dele(250, 3)])  # BED 0-250; REF span 249-253

# Hand-worked expectations (written before any hap.py run on these files; reasoning in the proposal document).
# Per case: {type: (TRUTH.TOTAL, TRUTH.TP, TRUTH.FN, QUERY.TOTAL, QUERY.FP, QUERY.UNK, FP.gt)}, then the hand
# rule 1 inputs (snp, indel, other from count_truth_records) and the rule 1 outcome given the hand hap.py counts.
Z = (0, 0, 0, 0, 0, 0, 0)
HAND = {
    "c01a_hetalt_snv": ({"SNP": (3, 3, 0, 3, 0, 0, 0), "INDEL": Z}, (2, 0, 1), "pass (bounds)"),
    "c01b_hetalt_snv_query_het": ({"SNP": (3, 2, 1, 3, 1, 0, 1), "INDEL": Z}, (2, 0, 1), "pass (bounds)"),
    "c02_hetalt_mixed": ({"SNP": (2, 2, 0, 2, 0, 0, 0), "INDEL": (1, 1, 0, 1, 0, 0, 0)}, (2, 0, 1), "pass (bounds)"),
    "c03a_mnp": ({"SNP": (3, 3, 0, 4, 0, 0, 0), "INDEL": Z}, (2, 0, 1), "pass (bounds)"),
    "c03b_complex": ({"SNP": (2, 2, 0, 3, 0, 0, 0), "INDEL": (1, 1, 0, 1, 0, 0, 0)}, (2, 0, 1), "pass (bounds)"),
    "c04_phased": ({"SNP": (5, 5, 0, 5, 0, 0, 0), "INDEL": Z}, (5, 0, 0), "pass (exact)"),
    "c05a_missing_gt": ({"SNP": (2, 2, 0, 3, 1, 0, 0), "INDEL": Z}, (3, 0, 0), "error (exact, SNP 2 != 3)"),
    "c05b_half_call": ({"SNP": (3, 3, 0, 4, 1, 0, 0), "INDEL": Z}, (3, 0, 0), "pass (exact)"),
    "c06_homref": ({"SNP": (2, 2, 0, 3, 1, 0, 0), "INDEL": Z}, (3, 0, 0), "error (exact, SNP 2 != 3)"),
    "c07a_dup_truth": ({"SNP": (4, 2, 2, 3, 1, 0, 1), "INDEL": Z}, (4, 0, 0), "pass (exact)"),
    "c07b_dup_query": ({"SNP": (3, 2, 1, 4, 2, 0, 2), "INDEL": Z}, (3, 0, 0), "pass (exact)"),
    "c08_star": ({"SNP": (3, 3, 0, 3, 0, 0, 0), "INDEL": (1, 1, 0, 1, 0, 0, 0)}, (2, 1, 1), "pass (bounds)"),
    "c09_multisample_query": ({"SNP": (3, 3, 0, 3, 0, 0, 0), "INDEL": Z}, (3, 0, 0), "pass (exact)"),
    "c10a_truth_filters": ({"SNP": (3, 3, 0, 4, 1, 0, 0), "INDEL": Z}, (3, 0, 0), "pass (exact)"),
    "c10b_query_filters": ({"SNP": (4, 3, 1, 3, 0, 0, 0), "INDEL": Z}, (4, 0, 0), "pass (exact)"),
    "c11a_edges_truth_both": (
        {"SNP": (2, 2, 0, 4, 0, 2, 0), "INDEL": (1, 1, 0, 1, 0, 0, 0)},
        (2, 0, 0),
        "error (exact, INDEL 1 != 0)",
    ),
    "c11b_cross_end_both": ({"SNP": (1, 1, 0, 1, 0, 0, 0), "INDEL": (1, 1, 0, 1, 0, 0, 0)}, (1, 1, 0), "pass (exact)"),
    "c11c_edges_query_only": (
        {"SNP": (1, 1, 0, 3, 1, 1, 0), "INDEL": (0, 0, 0, 1, 1, 0, 0)},
        (1, 0, 0),
        "pass (exact)",
    ),
    "c11d_cross_end_query_only": (
        {"SNP": (1, 1, 0, 1, 0, 0, 0), "INDEL": (0, 0, 0, 1, 1, 0, 0)},
        (1, 0, 0),
        "pass (exact)",
    ),
    # round 2 (follow-ups)
    "c08b_star_query_only": ({"SNP": (3, 3, 0, 3, 0, 0, 0), "INDEL": (1, 1, 0, 1, 0, 0, 0)}, (3, 1, 0), "pass (exact)"),
    "c08c_star_truth_only": (
        {"SNP": (2, 2, 0, 3, 1, 0, 0), "INDEL": (1, 1, 0, 1, 0, 0, 0)},
        (2, 1, 1),
        "pass (bounds)",
    ),
    "c09b_multisample_query_swapped": ({"SNP": (3, 2, 1, 3, 1, 0, 1), "INDEL": Z}, (3, 0, 0), "pass (exact)"),
    "c11e_ins_before_start": (
        {"SNP": (1, 1, 0, 2, 0, 1, 0), "INDEL": (0, 0, 0, 1, 0, 1, 0)},
        (1, 0, 0),
        "pass (exact)",
    ),
    "c11f_ins_at_end": ({"SNP": (1, 1, 0, 2, 0, 1, 0), "INDEL": (1, 1, 0, 1, 0, 0, 0)}, (1, 1, 0), "pass (exact)"),
    # round 3 (follow-up; hand values written before the observation)
    "c12a_hetalt_two_deletions": (
        {"SNP": (2, 2, 0, 2, 0, 0, 0), "INDEL": (1, 1, 0, 1, 0, 0, 0)},
        (2, 1, 0),
        "pass (exact)",
    ),
    "c12b_hetalt_del_and_ins": (
        {"SNP": (2, 2, 0, 2, 0, 0, 0), "INDEL": (1, 1, 0, 1, 0, 0, 0)},
        (2, 1, 0),
        "pass (exact)",
    ),
    "c12c_unphased_homalt_indel": (
        {"SNP": (2, 2, 0, 2, 0, 0, 0), "INDEL": (1, 1, 0, 1, 0, 0, 0)},
        (2, 1, 0),
        "pass (exact)",
    ),
    "c12d_anchor_only_at_end": (
        {"SNP": (1, 1, 0, 1, 0, 0, 0), "INDEL": (1, 1, 0, 1, 0, 0, 0)},
        (1, 1, 0),
        "pass (exact)",
    ),
}
COLS = ["TRUTH.TOTAL", "TRUTH.TP", "TRUTH.FN", "QUERY.TOTAL", "QUERY.FP", "QUERY.UNK", "FP.gt"]


def main() -> None:
    assert set(HAND) == set(CASES)
    OUT.mkdir(exist_ok=True)
    for name, c in CASES.items():
        d = OUT / name
        d.mkdir(exist_ok=True)
        write_vcf(d / "truth.vcf", ("TRUTH",), c["truth"])
        write_vcf(d / "query.vcf", c["qsamples"], c["query"])
        (d / "confident.bed").write_text(f"chr20\t{c['bed'][0]}\t{c['bed'][1]}\n")
    rows = ["case\ttype\t" + "\t".join(COLS) + "\trule1_snp\trule1_indel\trule1_other\trule1_outcome\n"]
    for name, (counts, (s, i, o), outcome) in HAND.items():
        for t in ("SNP", "INDEL"):
            rows.append(f"{name}\t{t}\t" + "\t".join(map(str, counts[t])) + f"\t{s}\t{i}\t{o}\t{outcome}\n")
    (OUT / "expected_hand.tsv").write_text("".join(rows))


if __name__ == "__main__":
    main()
