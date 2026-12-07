import re


_SIMPLE_PROTEIN_SUBSTITUTION = re.compile(
    r"^p\.\(?[a-z]{3}\d+[a-z]{3}\)?$",
    re.IGNORECASE,
)

_PROTEIN_DELINS_PTC = re.compile(
    r"delins(?:[a-z]{3})*?ter",
    re.IGNORECASE,
)


_C_INTERVAL = re.compile(r"^c\.(\d+)([+-]\d+)?_(\d+)([+-]\d+)?")


def _crosses_exon_boundary(c_notation: str) -> bool:
    match = _C_INTERVAL.match(c_notation)
    if not match:
        return False
    start, start_offset, end, end_offset = match.groups()
    if not start_offset or not end_offset:
        return True
    if start == end and start_offset[0] == end_offset[0]:
        return False
    return not (
        int(end) == int(start) + 1
        and start_offset[0] == "+"
        and end_offset[0] == "-"
    )


def _delins_protein_type(p_notation: str) -> str:
    """Return the rule-facing type of a coding DNA delins consequence.

    HGVS DNA and protein operations are independent. A multi-nucleotide DNA
    delins can encode a single amino-acid substitution, deletion, insertion,
    duplication, or a protein delins. ENIGMA Figure 1A routing therefore uses
    the normalized protein consequence instead of the DNA operation name.
    """
    p = (p_notation or "").lower()
    if not p or "?" in p:
        return "delins"
    if _PROTEIN_DELINS_PTC.search(p):
        # Preserve the DNA/protein delins identity while routing its verified
        # premature termination consequence through the Table 4 PTC branch.
        return "ptc_delins"
    if "delins" in p:
        return "inframe_delins"
    if "del" in p:
        return "inframe_deletion"
    if "dup" in p or "ins" in p:
        return "inframe_insertion"
    if _SIMPLE_PROTEIN_SUBSTITUTION.fullmatch(p):
        return "missense"
    return "delins"


def infer_variant_type(c_notation: str, p_notation: str) -> str:
    """Infer the normalized variant type used by ENIGMA rule modules."""
    c = (c_notation or "").lower()
    p = (p_notation or "").lower()

    # 5'UTR: c.-N notation (negative position before start codon, e.g. c.-10A>G)
    # Must be checked before the generic "-" in c check to avoid "intronic" misclassification
    if re.match(r"c\.-\d", c):
        return "5utr"
    # 3'UTR: c.*N notation (after stop codon, e.g. c.*10A>G)
    if "*" in c:
        return "3utr"

    # Exon-level CNV HGVS contains intronic boundary markers (+1/-1), but
    # these markers describe the duplicated/deleted interval. Detect the
    # complete CNV notation before the generic splice-site check below.
    if "(" in c and "del" in c:
        return "exon_deletion"
    if "(" in c and "dup" in c:
        return "exon_duplication"

    if ("+" in c or "-" in c) and not _crosses_exon_boundary(c):
        offsets = re.findall(r"[+-](\d+)", c)
        if any(int(offset) <= 2 for offset in offsets):
            return "splice_site"
        return "intronic"

    if "fs" in p or "fster" in p:
        return "frameshift"
    if re.match(r"p\.\(?ter\d+.+extter", p):
        return "stop_lost"
    if re.search(r"[a-z]{3}\d+ter(?:\)|$)", p) and "fs" not in p:
        return "nonsense"
    # Initiation codon: Met at position 1 only.
    # Must match Met1 followed by a letter (amino acid), not a digit.
    # Without this guard, Met1083, Met1121 etc. would be wrongly caught.
    if re.match(r"p\.\(?met1(?:[a-z]|\?)", p):
        return "initiation_codon"
    if p and "=" in p:
        return "synonymous"
    protein_confirms_inframe = bool(
        p
        and "?" not in p
        and "fs" not in p
        and re.search(r"(?:delins|del|dup|ins)", p)
    )
    if "delins" in c:
        return _delins_protein_type(p)
    if "del" in c:
        return "inframe_deletion" if protein_confirms_inframe else "deletion"
    if "ins" in c:
        return "inframe_insertion" if protein_confirms_inframe else "insertion"
    if "dup" in c:
        return "inframe_insertion" if protein_confirms_inframe else "duplication"
    if p and "=" not in p and "?" not in p and "fs" not in p and "ter" not in p:
        return "missense"
    return "unknown"
