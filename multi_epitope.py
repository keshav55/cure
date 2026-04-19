"""
Multi-Epitope Vaccine Optimizer — select and order peptides for an mRNA construct.

A multi-epitope vaccine encodes several neoantigen peptides in a single mRNA
molecule, separated by proteasomal cleavage linkers. The challenge: which
peptides to include (out of hundreds of candidates) and in what order.

This module optimizes both selection and ordering:

Selection (optimize_epitope_set):
  - Maximize total immunogenicity
  - Maximize HLA allele coverage (complementary binding)
  - Minimize redundant gene coverage (diverse tumor targets)
  - Penalize epitope-epitope junctional epitopes

Ordering (design_construct):
  - Arrange selected epitopes to minimize false junctional peptides
  - Insert appropriate linkers (AAY for MHC-I, GPGPG for MHC-II)
  - Output the full concatenated amino acid sequence

Usage:
    from multi_epitope import optimize_epitope_set, design_construct
    from pipeline import PeptideCandidate
    from hla_typing import HLAProfile

    top = optimize_epitope_set(candidates, n=10, hla_profile=profile)
    construct = design_construct(top, linker="AAY")
"""

import itertools
import math
from dataclasses import dataclass, field
from typing import Optional

from pipeline import PeptideCandidate, optimize_codons, design_mrna_construct
from hla_typing import HLAProfile, DEFAULT_PROFILES, get_allele_frequency, normalize_allele


# ── Amino acid properties for junctional epitope checking ──

# Amino acids that commonly anchor MHC-I binding (C-terminal preferences)
# Strong anchors at P2 and P-omega (C-terminus) positions
MHC_I_C_TERMINAL_ANCHORS = set("LIVFMYW")  # hydrophobic residues preferred at C-terminus
MHC_I_P2_ANCHORS = set("LIVFMYWA")  # position 2 anchors

# Known proteasomal cleavage motifs (C-terminal residues favored by proteasome)
PROTEASOME_CLEAVAGE_AFTER = set("RKYLF")  # proteasome cleaves after these

# Linker sequences and their properties
LINKERS = {
    "AAY": {
        "sequence": "AAY",
        "type": "MHC-I",
        "description": "Alanine-Alanine-Tyrosine: proteasomal cleavage site for MHC-I epitopes",
    },
    "GPGPG": {
        "sequence": "GPGPG",
        "type": "MHC-II",
        "description": "Glycine-Proline repeats: flexible linker for MHC-II epitopes, disrupts secondary structure",
    },
    "KK": {
        "sequence": "KK",
        "type": "cathepsin",
        "description": "Di-lysine: cathepsin cleavage site for endosomal processing",
    },
    "EAAAK": {
        "sequence": "EAAAK",
        "type": "rigid",
        "description": "Alpha-helical rigid linker: prevents domain interference",
    },
}


def check_junctional_epitopes(seq1: str, linker: str, seq2: str, lengths: tuple = (8, 9, 10, 11)) -> list[str]:
    """Check if joining two epitopes with a linker creates false MHC-I binding peptides.

    When two epitopes are concatenated with a linker, the junction region
    (end of seq1 + linker + start of seq2) can accidentally create new
    8-11mer peptides that bind MHC. These "junctional epitopes" could
    trigger autoimmune responses against normal proteins.

    Args:
        seq1: C-terminal region of first epitope
        linker: Linker sequence (e.g., "AAY")
        seq2: N-terminal region of second epitope
        lengths: Peptide lengths to check (MHC-I typically binds 8-11mers)

    Returns:
        List of potential junctional peptide sequences found
    """
    junction = seq1 + linker + seq2
    junctional = []

    for length in lengths:
        # Scan all windows that span the junction (include part of seq1 and/or seq2)
        # The junction region starts at len(seq1) - length + 1 (if positive)
        # and ends where the window would be entirely within seq2
        junction_start = len(seq1)  # where linker begins
        junction_end = len(seq1) + len(linker)  # where seq2 begins

        for i in range(len(junction) - length + 1):
            window_end = i + length
            # Only consider windows that actually span the junction
            # (overlap with the linker region)
            if i < junction_end and window_end > junction_start:
                peptide = junction[i:window_end]
                # Check if this looks like it could bind MHC-I
                if _looks_like_mhc_binder(peptide):
                    junctional.append(peptide)

    return junctional


def _looks_like_mhc_binder(peptide: str) -> bool:
    """Heuristic check if a peptide has MHC-I binding motifs.

    A proper check would use MHCflurry, but for construct optimization
    we use fast heuristics based on known anchor residue preferences.
    This catches the obvious cases -- the final construct should still
    be validated with a real binding predictor.

    Checks:
    1. C-terminal residue is a hydrophobic anchor
    2. Position 2 residue is a common anchor
    3. Length is in the MHC-I range
    """
    if len(peptide) < 8 or len(peptide) > 11:
        return False

    # C-terminal anchor (most important for MHC-I binding)
    c_term = peptide[-1]
    # Position 2 anchor (1-indexed, so index 1)
    p2 = peptide[1]

    # Both anchor positions must have favorable residues
    has_c_anchor = c_term in MHC_I_C_TERMINAL_ANCHORS
    has_p2_anchor = p2 in MHC_I_P2_ANCHORS

    return has_c_anchor and has_p2_anchor


def _junction_penalty(seq1: str, linker: str, seq2: str) -> int:
    """Count the number of potential junctional epitopes between two sequences."""
    return len(check_junctional_epitopes(seq1, linker, seq2))


@dataclass
class EpitopeSelection:
    """Result of epitope set optimization."""
    epitopes: list[PeptideCandidate]
    total_score: float
    hla_coverage: dict[str, list[str]]  # allele -> list of covering epitope peptides
    gene_coverage: dict[str, int]  # gene -> count of epitopes from that gene
    population_coverage: float
    junctional_epitope_count: int


def optimize_epitope_set(
    candidates: list[PeptideCandidate],
    n: int = 10,
    hla_profile: Optional[HLAProfile] = None,
    alleles: Optional[list[str]] = None,
    weights: Optional[dict] = None,
) -> EpitopeSelection:
    """Select the optimal set of N epitopes from candidates for a multi-epitope vaccine.

    Uses a greedy algorithm with refinement:
    1. Start with the highest-scoring epitope
    2. Add epitopes that maximize marginal gain (new HLA coverage + new gene + high score)
    3. After initial selection, try pairwise swaps to improve

    Args:
        candidates: Ranked list of PeptideCandidate objects (from pipeline)
        n: Number of epitopes to select
        hla_profile: Patient's HLA profile. If None, uses generic profile.
        alleles: Explicit list of alleles to optimize for (overrides hla_profile)
        weights: Override scoring weights. Keys:
            "immunogenicity" (default 0.4)
            "hla_coverage" (default 0.3)
            "gene_diversity" (default 0.2)
            "junctional_penalty" (default 0.1)

    Returns:
        EpitopeSelection with the optimized set and coverage report
    """
    if not candidates:
        return EpitopeSelection([], 0.0, {}, {}, 0.0, 0)

    n = min(n, len(candidates))

    # Resolve alleles to optimize for
    if alleles:
        target_alleles = [normalize_allele(a) for a in alleles]
    elif hla_profile:
        target_alleles = hla_profile.all_alleles
    else:
        target_alleles = DEFAULT_PROFILES["generic"].all_alleles

    target_alleles = list(set(target_alleles))  # deduplicate

    # Scoring weights
    w = {
        "immunogenicity": 0.4,
        "hla_coverage": 0.3,
        "gene_diversity": 0.2,
        "junctional_penalty": 0.1,
    }
    if weights:
        w.update(weights)

    # Precompute: which alleles does each candidate potentially bind?
    # Use affinity threshold: < 500 nM = strong binder, < 2000 nM = weak binder
    # For multi-allele, we approximate: if a peptide binds one allele well,
    # score it proportionally for related alleles based on supertype grouping
    candidate_allele_map = _estimate_allele_binding(candidates, target_alleles)

    # Normalize immunogenicity scores to 0-1 range for fair weighting
    max_immuno = max((c.immunogenicity_score for c in candidates), default=1.0)
    if max_immuno == 0:
        max_immuno = 1.0

    # ── Greedy selection ──
    selected_indices: list[int] = []
    covered_alleles: set[str] = set()
    covered_genes: dict[str, int] = {}

    for step in range(n):
        best_idx = -1
        best_marginal = -float("inf")

        for i, cand in enumerate(candidates):
            if i in selected_indices:
                continue

            # Immunogenicity component (normalized)
            immuno_score = cand.immunogenicity_score / max_immuno

            # HLA coverage component: how many NEW alleles does this cover?
            cand_alleles = candidate_allele_map.get(i, set())
            new_alleles = cand_alleles - covered_alleles
            hla_score = len(new_alleles) / max(len(target_alleles), 1)

            # Gene diversity component: penalize redundant genes
            gene = cand.gene
            gene_count = covered_genes.get(gene, 0)
            # Diminishing returns: first epitope from a gene = 1.0, second = 0.3, third = 0.1
            if gene_count == 0:
                gene_score = 1.0
            elif gene_count == 1:
                gene_score = 0.3
            elif gene_count == 2:
                gene_score = 0.1
            else:
                gene_score = 0.0

            # Junctional penalty: check against the last selected epitope
            junction_score = 1.0
            if selected_indices:
                last = candidates[selected_indices[-1]]
                junctions = _junction_penalty(last.peptide, "AAY", cand.peptide)
                junction_score = max(0.0, 1.0 - junctions * 0.2)

            # Combined marginal score
            marginal = (
                w["immunogenicity"] * immuno_score
                + w["hla_coverage"] * hla_score
                + w["gene_diversity"] * gene_score
                + w["junctional_penalty"] * (junction_score - 1.0)  # penalty only
            )

            if marginal > best_marginal:
                best_marginal = marginal
                best_idx = i

        if best_idx < 0:
            break

        selected_indices.append(best_idx)
        covered_alleles.update(candidate_allele_map.get(best_idx, set()))
        gene = candidates[best_idx].gene
        covered_genes[gene] = covered_genes.get(gene, 0) + 1

    # ── Refinement: try swaps ──
    improved = True
    max_rounds = 3
    round_num = 0
    while improved and round_num < max_rounds:
        improved = False
        round_num += 1
        for slot in range(len(selected_indices)):
            current_score = _score_set(
                [candidates[i] for i in selected_indices],
                candidate_allele_map, selected_indices, target_alleles, max_immuno, w
            )
            best_swap_score = current_score
            best_swap_idx = -1

            for j, cand in enumerate(candidates):
                if j in selected_indices:
                    continue
                # Try swapping
                trial = selected_indices.copy()
                trial[slot] = j
                trial_score = _score_set(
                    [candidates[i] for i in trial],
                    candidate_allele_map, trial, target_alleles, max_immuno, w
                )
                if trial_score > best_swap_score:
                    best_swap_score = trial_score
                    best_swap_idx = j

            if best_swap_idx >= 0:
                selected_indices[slot] = best_swap_idx
                improved = True

    # Build result
    selected = [candidates[i] for i in selected_indices]

    # Build coverage report
    hla_cov = {}
    for idx in selected_indices:
        cand = candidates[idx]
        for allele in candidate_allele_map.get(idx, set()):
            if allele not in hla_cov:
                hla_cov[allele] = []
            hla_cov[allele].append(cand.peptide)

    gene_cov = {}
    for cand in selected:
        gene_cov[cand.gene] = gene_cov.get(cand.gene, 0) + 1

    total = sum(c.immunogenicity_score for c in selected)

    # Count junctional epitopes in the default ordering
    junction_count = 0
    for i in range(len(selected) - 1):
        junction_count += _junction_penalty(selected[i].peptide, "AAY", selected[i + 1].peptide)

    # Population coverage estimate
    pop_cov = _estimate_population_coverage(list(hla_cov.keys()))

    return EpitopeSelection(
        epitopes=selected,
        total_score=total,
        hla_coverage=hla_cov,
        gene_coverage=gene_cov,
        population_coverage=pop_cov,
        junctional_epitope_count=junction_count,
    )


def _score_set(
    epitopes: list[PeptideCandidate],
    allele_map: dict[int, set[str]],
    indices: list[int],
    target_alleles: list[str],
    max_immuno: float,
    weights: dict,
) -> float:
    """Score an epitope set for the optimization loop."""
    if not epitopes:
        return 0.0

    # Immunogenicity
    immuno = sum(e.immunogenicity_score / max_immuno for e in epitopes) / len(epitopes)

    # HLA coverage
    covered = set()
    for idx in indices:
        covered.update(allele_map.get(idx, set()))
    hla = len(covered) / max(len(target_alleles), 1)

    # Gene diversity (Shannon entropy, normalized)
    gene_counts: dict[str, int] = {}
    for e in epitopes:
        gene_counts[e.gene] = gene_counts.get(e.gene, 0) + 1
    n = len(epitopes)
    if n > 0 and len(gene_counts) > 1:
        entropy = -sum((c / n) * math.log2(c / n) for c in gene_counts.values())
        max_entropy = math.log2(n)
        gene_div = entropy / max_entropy if max_entropy > 0 else 0
    else:
        gene_div = 0.0 if len(gene_counts) <= 1 else 1.0

    # Junctional penalty
    junctions = 0
    for i in range(len(epitopes) - 1):
        junctions += _junction_penalty(epitopes[i].peptide, "AAY", epitopes[i + 1].peptide)
    junction_score = max(0.0, 1.0 - junctions * 0.05)

    return (
        weights["immunogenicity"] * immuno
        + weights["hla_coverage"] * hla
        + weights["gene_diversity"] * gene_div
        + weights["junctional_penalty"] * (junction_score - 1.0)
    )


def _estimate_allele_binding(
    candidates: list[PeptideCandidate],
    target_alleles: list[str],
) -> dict[int, set[str]]:
    """Estimate which target alleles each candidate can bind.

    Without running MHCflurry for every allele (expensive), we use HLA
    supertype grouping. Alleles in the same supertype share peptide binding
    preferences, so a peptide binding one allele likely binds others in
    the same supertype.

    HLA supertypes (Sidney et al. 2008):
    - A2: A*02:01, A*02:02, A*02:03, A*02:06, A*68:02, A*69:01
    - A3: A*03:01, A*11:01, A*31:01, A*33:01, A*68:01
    - A1: A*01:01, A*26:01, A*32:01, A*30:02
    - A24: A*24:02, A*23:01
    - B7: B*07:02, B*35:01, B*51:01, B*53:01, B*55:01
    - B44: B*44:02, B*44:03, B*18:01, B*40:01, B*41:01
    - B27: B*27:05, B*14:02, B*15:01
    - B58: B*57:01, B*58:01
    - B62: B*40:01, B*13:02
    - C1: C*01:02, C*03:03, C*03:04, C*08:02, C*12:03, C*14:02, C*16:01
    - C2: C*02:02, C*04:01, C*05:01, C*06:02, C*07:01, C*07:02, C*15:02, C*17:01
    """
    SUPERTYPES = {
        "A2": {"A*02:01", "A*02:02", "A*02:03", "A*02:06", "A*68:02", "A*69:01"},
        "A3": {"A*03:01", "A*11:01", "A*31:01", "A*33:01", "A*68:01"},
        "A1": {"A*01:01", "A*26:01", "A*32:01", "A*30:02"},
        "A24": {"A*24:02", "A*23:01"},
        "B7": {"B*07:02", "B*35:01", "B*51:01", "B*53:01", "B*55:01"},
        "B44": {"B*44:02", "B*44:03", "B*18:01", "B*40:01", "B*41:01"},
        "B27": {"B*27:05", "B*14:02", "B*15:01"},
        "B58": {"B*57:01", "B*58:01"},
        "B62": {"B*40:01", "B*13:02"},
        "C1": {"C*01:02", "C*03:03", "C*03:04", "C*08:02", "C*12:03", "C*14:02", "C*16:01"},
        "C2": {"C*02:02", "C*04:01", "C*05:01", "C*06:02", "C*07:01", "C*07:02", "C*15:02", "C*17:01"},
    }

    # Build reverse lookup: allele -> supertype
    allele_to_supertype: dict[str, str] = {}
    for st, members in SUPERTYPES.items():
        for member in members:
            allele_to_supertype[member] = st

    # Build target allele supertypes
    target_set = set(target_alleles)
    target_supertypes: dict[str, set[str]] = {}  # supertype -> target alleles in it
    for allele in target_alleles:
        st = allele_to_supertype.get(allele)
        if st:
            if st not in target_supertypes:
                target_supertypes[st] = set()
            target_supertypes[st].add(allele)

    result: dict[int, set[str]] = {}

    for i, cand in enumerate(candidates):
        bound_alleles: set[str] = set()

        # If the candidate has binding data (from predict_mhc_binding),
        # it was scored against one allele. Use that as the anchor.
        if cand.mhc_affinity_nm > 0 and cand.mhc_affinity_nm < 2000:
            # The pipeline scored against a specific allele -- infer which
            # supertype that allele belongs to and extend to relatives
            # For now, assume A*02:01 as the default scoring allele
            # (matches pipeline.py default)
            scored_supertype = "A2"

            # The candidate binds all target alleles in the same supertype
            if scored_supertype in target_supertypes:
                bound_alleles.update(target_supertypes[scored_supertype])

        # Also check based on peptide length and anchor residues
        # 9-mers and 10-mers have the broadest binding
        if len(cand.peptide) in (9, 10):
            # Check C-terminal anchor compatibility with each locus
            c_term = cand.peptide[-1]
            p2 = cand.peptide[1] if len(cand.peptide) > 1 else ""

            # HLA-A supertypes: A2 likes L/V/I/M at C-term, A3 likes K/R
            if c_term in "LVIM" and p2 in "LVM":
                if "A2" in target_supertypes:
                    bound_alleles.update(target_supertypes["A2"])
            if c_term in "KR" and p2 in "LVIMFYW":
                if "A3" in target_supertypes:
                    bound_alleles.update(target_supertypes["A3"])
            if c_term in "Y" and p2 in "TSADE":
                if "A1" in target_supertypes:
                    bound_alleles.update(target_supertypes["A1"])
            if c_term in "LIVFMYW" and p2 in "YF":
                if "A24" in target_supertypes:
                    bound_alleles.update(target_supertypes["A24"])

            # HLA-B supertypes
            if c_term in "LIVM" and p2 in "P":
                if "B7" in target_supertypes:
                    bound_alleles.update(target_supertypes["B7"])
            if c_term in "FYW" and p2 in "DE":
                if "B44" in target_supertypes:
                    bound_alleles.update(target_supertypes["B44"])

            # HLA-C: most C alleles have broader binding -- assign based on length
            for st_name, st_alleles in target_supertypes.items():
                if st_name.startswith("C"):
                    # C alleles are more promiscuous, add if peptide is 9-mer
                    if len(cand.peptide) == 9:
                        bound_alleles.update(st_alleles)

        # Also: directly include alleles if they match the explicit tested allele
        # (candidate may have been tested via predict_mhc_binding for that allele)
        for allele in target_set:
            if allele in bound_alleles:
                continue
            # If no binding info, conservatively skip

        if bound_alleles:
            result[i] = bound_alleles & target_set  # only count target alleles

    return result


def _estimate_population_coverage(alleles: list[str]) -> float:
    """Quick population coverage estimate using allele frequencies."""
    from hla_typing import population_coverage as pc
    if not alleles:
        return 0.0
    return pc(alleles, "global")


def design_construct(
    epitopes: list[PeptideCandidate],
    linker: str = "AAY",
    optimize_order: bool = True,
    include_signal: bool = False,
) -> dict:
    """Design the multi-epitope mRNA vaccine construct.

    Orders epitopes to minimize junctional epitopes, adds linkers,
    and returns the full construct with metadata.

    Args:
        epitopes: Selected epitopes (from optimize_epitope_set)
        linker: Linker sequence ("AAY" for MHC-I, "GPGPG" for MHC-II)
        optimize_order: If True, reorder epitopes to minimize junctional epitopes
        include_signal: If True, prepend a signal peptide for MHC presentation

    Returns:
        Dict with construct details:
        - peptide_sequence: full amino acid sequence
        - mrna_sequence: codon-optimized mRNA with UTRs
        - epitope_order: list of epitope peptides in construct order
        - junctional_count: number of potential junctional epitopes
        - total_length_aa: amino acid length
        - total_length_nt: nucleotide length
    """
    if not epitopes:
        return {
            "peptide_sequence": "",
            "mrna_sequence": "",
            "epitope_order": [],
            "junctional_count": 0,
            "total_length_aa": 0,
            "total_length_nt": 0,
        }

    if optimize_order and len(epitopes) > 1:
        ordered = _optimize_order(epitopes, linker)
    else:
        ordered = epitopes

    # Build the peptide sequence
    peptide_parts = [e.peptide for e in ordered]

    # Optional signal peptide (for endogenous MHC-I presentation)
    # Using human beta-2 microglobulin signal peptide
    signal = "MSRSVALAVLALLSLSGLEAI" if include_signal else ""

    peptide_sequence = signal + linker.join(peptide_parts)

    # Design mRNA
    mrna_sequence = design_mrna_construct(peptide_sequence, include_utr=True)

    # Count junctional epitopes in final construct
    junction_count = 0
    for i in range(len(ordered) - 1):
        junction_count += _junction_penalty(ordered[i].peptide, linker, ordered[i + 1].peptide)

    return {
        "peptide_sequence": peptide_sequence,
        "mrna_sequence": mrna_sequence,
        "epitope_order": peptide_parts,
        "junctional_count": junction_count,
        "total_length_aa": len(peptide_sequence),
        "total_length_nt": len(mrna_sequence),
        "linker": linker,
        "signal_peptide": signal if include_signal else None,
    }


def _optimize_order(epitopes: list[PeptideCandidate], linker: str) -> list[PeptideCandidate]:
    """Order epitopes to minimize junctional epitopes.

    For small N (<=8): try all permutations (brute force).
    For larger N: greedy nearest-neighbor with junctional penalty.
    """
    n = len(epitopes)

    if n <= 8:
        # Brute force: try all permutations
        best_order = epitopes
        best_junctions = _total_junctions(epitopes, linker)

        for perm in itertools.permutations(range(n)):
            candidate_order = [epitopes[i] for i in perm]
            junctions = _total_junctions(candidate_order, linker)
            if junctions < best_junctions:
                best_junctions = junctions
                best_order = candidate_order

        return best_order
    else:
        # Greedy: start with the epitope that has the fewest junctional
        # issues overall, then greedily add the one with least junctional
        # penalty to the current last epitope
        remaining = list(range(n))
        order = []

        # Start with the first epitope (highest immunogenicity, already sorted)
        order.append(remaining.pop(0))

        while remaining:
            last = epitopes[order[-1]]
            best_next = remaining[0]
            best_penalty = _junction_penalty(last.peptide, linker, epitopes[remaining[0]].peptide)

            for idx in remaining[1:]:
                penalty = _junction_penalty(last.peptide, linker, epitopes[idx].peptide)
                if penalty < best_penalty:
                    best_penalty = penalty
                    best_next = idx

            order.append(best_next)
            remaining.remove(best_next)

        return [epitopes[i] for i in order]


def _total_junctions(epitopes: list[PeptideCandidate], linker: str) -> int:
    """Count total junctional epitopes across all adjacent pairs."""
    total = 0
    for i in range(len(epitopes) - 1):
        total += _junction_penalty(epitopes[i].peptide, linker, epitopes[i + 1].peptide)
    return total


def coverage_report(epitopes: list[PeptideCandidate], hla_profile: Optional[HLAProfile] = None) -> str:
    """Generate a readable coverage report for a set of epitopes.

    Shows which alleles each epitope covers and overall statistics.

    Args:
        epitopes: Selected epitopes
        hla_profile: Patient HLA profile (uses generic if None)

    Returns:
        Formatted string report
    """
    if hla_profile is None:
        hla_profile = DEFAULT_PROFILES["generic"]

    target_alleles = list(hla_profile.unique_alleles)

    # Run binding estimation
    allele_map = _estimate_allele_binding(epitopes, target_alleles)

    lines = []
    lines.append("=" * 70)
    lines.append("  MULTI-EPITOPE COVERAGE REPORT")
    lines.append("=" * 70)
    lines.append("")
    lines.append(f"  Patient HLA: {', '.join(sorted(hla_profile.all_alleles))}")
    lines.append(f"  Unique alleles: {len(hla_profile.unique_alleles)}")
    lines.append(f"  Epitopes selected: {len(epitopes)}")
    lines.append("")

    # Per-epitope detail
    lines.append("  Epitope Details:")
    lines.append("  " + "-" * 66)
    for i, ep in enumerate(epitopes):
        alleles = allele_map.get(i, set())
        allele_str = ", ".join(sorted(alleles)) if alleles else "(no predicted binding)"
        lines.append(f"  #{i+1:2d}  {ep.peptide:15s}  gene={ep.gene:8s}  "
                      f"immuno={ep.immunogenicity_score:.3f}  alleles: {allele_str}")

    lines.append("")

    # Per-allele coverage
    allele_coverage: dict[str, list[str]] = {}
    for i, ep in enumerate(epitopes):
        for allele in allele_map.get(i, set()):
            if allele not in allele_coverage:
                allele_coverage[allele] = []
            allele_coverage[allele].append(ep.peptide)

    lines.append("  Allele Coverage:")
    lines.append("  " + "-" * 66)
    for allele in sorted(target_alleles):
        covering = allele_coverage.get(allele, [])
        freq = get_allele_frequency(allele)
        status = "COVERED" if covering else "NOT COVERED"
        lines.append(f"  {allele:12s}  freq={freq:.1%}  {status}  "
                      f"({len(covering)} epitope{'s' if len(covering) != 1 else ''})")

    covered_count = len(allele_coverage)
    total_count = len(target_alleles)
    lines.append("")
    lines.append(f"  Coverage: {covered_count}/{total_count} alleles "
                  f"({covered_count/total_count:.0%})")

    # Gene diversity
    genes: dict[str, int] = {}
    for ep in epitopes:
        genes[ep.gene] = genes.get(ep.gene, 0) + 1

    lines.append("")
    lines.append("  Gene Distribution:")
    lines.append("  " + "-" * 66)
    for gene, count in sorted(genes.items(), key=lambda x: -x[1]):
        bar = "#" * count
        lines.append(f"  {gene:10s}  {count:2d}  {bar}")

    lines.append("")
    lines.append("=" * 70)

    return "\n".join(lines)


if __name__ == "__main__":
    # Demo with synthetic candidates
    print("=== Multi-Epitope Vaccine Optimizer Demo ===\n")

    # Create synthetic candidates for demonstration
    demo_candidates = [
        PeptideCandidate("YLVPQQGFL", "YLVPQQGAL", "KRAS", 12, 9,
                         mhc_affinity_nm=45.0, mhc_presentation=0.92,
                         immunogenicity_score=0.88),
        PeptideCandidate("VVVGAVGVGK", "VVVGAVGVGK", "KRAS", 12, 10,
                         mhc_affinity_nm=120.0, mhc_presentation=0.85,
                         immunogenicity_score=0.82),
        PeptideCandidate("HMTEVVRRC", "HMTEVVRHC", "TP53", 175, 9,
                         mhc_affinity_nm=200.0, mhc_presentation=0.78,
                         immunogenicity_score=0.79),
        PeptideCandidate("DNTFRHSVV", "DNTFWHSVV", "TP53", 248, 9,
                         mhc_affinity_nm=350.0, mhc_presentation=0.71,
                         immunogenicity_score=0.75),
        PeptideCandidate("LATEKSRWL", "LATEKSRWL", "BRAF", 600, 9,
                         mhc_affinity_nm=80.0, mhc_presentation=0.89,
                         immunogenicity_score=0.85),
        PeptideCandidate("KIGDFGLATV", "KIGDFGLATV", "BRAF", 600, 10,
                         mhc_affinity_nm=15.0, mhc_presentation=0.95,
                         immunogenicity_score=0.91),
        PeptideCandidate("STRDPLSEITK", "STRDPLSEITK", "PIK3CA", 545, 11,
                         mhc_affinity_nm=450.0, mhc_presentation=0.65,
                         immunogenicity_score=0.68),
        PeptideCandidate("KITDFGRAK", "KITDFGRAK", "EGFR", 858, 9,
                         mhc_affinity_nm=180.0, mhc_presentation=0.80,
                         immunogenicity_score=0.77),
    ]

    # Optimize
    profile = HLAProfile(
        hla_a=["A*02:01", "A*24:02"],
        hla_b=["B*07:02", "B*44:02"],
        hla_c=["C*07:01", "C*04:01"],
    )

    selection = optimize_epitope_set(demo_candidates, n=5, hla_profile=profile)

    print(f"Selected {len(selection.epitopes)} epitopes:")
    for i, ep in enumerate(selection.epitopes):
        print(f"  #{i+1} {ep.peptide} ({ep.gene} pos {ep.mutation_position}) "
              f"immuno={ep.immunogenicity_score:.3f}")
    print(f"\nTotal immunogenicity: {selection.total_score:.3f}")
    print(f"Genes covered: {selection.gene_coverage}")
    print(f"HLA alleles covered: {list(selection.hla_coverage.keys())}")
    print(f"Population coverage: {selection.population_coverage:.1%}")
    print(f"Junctional epitopes: {selection.junctional_epitope_count}")

    # Design construct
    print("\n--- Construct Design ---")
    construct = design_construct(selection.epitopes, linker="AAY")
    print(f"Peptide sequence ({construct['total_length_aa']} aa):")
    print(f"  {construct['peptide_sequence']}")
    print(f"Epitope order: {' -- AAY -- '.join(construct['epitope_order'])}")
    print(f"Junctional epitopes after ordering: {construct['junctional_count']}")
    print(f"mRNA length: {construct['total_length_nt']} nt")

    # Coverage report
    print()
    print(coverage_report(selection.epitopes, profile))

    # Check junctional epitopes example
    print("\n--- Junctional Epitope Check ---")
    junctions = check_junctional_epitopes("YLVPQQGFL", "AAY", "HMTEVVRRC")
    print(f"YLVPQQGFL --AAY-- HMTEVVRRC:")
    if junctions:
        for j in junctions:
            print(f"  WARNING: potential junctional epitope: {j}")
    else:
        print("  No junctional epitopes detected")
