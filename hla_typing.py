"""
HLA Typing Module — patient HLA allele profiles and population coverage.

HLA (Human Leukocyte Antigen) molecules present peptides on the cell surface.
Every human has 6 HLA class I alleles (2x HLA-A, 2x HLA-B, 2x HLA-C) inherited
from their parents. Different alleles bind different peptides, so a vaccine that
targets one allele may not work for patients with different alleles.

This module:
  1. Represents a patient's HLA profile (6 alleles)
  2. Provides population frequency data for common alleles
  3. Estimates population coverage for a set of alleles
  4. Parses HLA allele strings in various formats

Frequency data from Allele Frequency Net Database (AFND) — global averages
across published studies. These are approximate and vary by ethnicity.

Usage:
    from hla_typing import HLAProfile, parse_hla_input, population_coverage

    profile = HLAProfile(
        hla_a=["A*02:01", "A*01:01"],
        hla_b=["B*07:02", "B*44:02"],
        hla_c=["C*07:01", "C*05:01"],
    )

    coverage = population_coverage(profile.all_alleles)
"""

import re
from dataclasses import dataclass, field
from typing import Optional


# ── HLA allele frequency data ──
# Source: Allele Frequency Net Database (AFND), global averages
# Frequencies are expressed as decimal fractions (0.29 = 29%)

HLA_A_FREQ = {
    "A*02:01": 0.29,
    "A*01:01": 0.15,
    "A*03:01": 0.13,
    "A*24:02": 0.12,
    "A*11:01": 0.11,
    "A*68:01": 0.05,
    "A*26:01": 0.04,
    "A*31:01": 0.03,
    "A*32:01": 0.03,
    "A*29:02": 0.03,
    "A*33:01": 0.02,
    "A*23:01": 0.02,
    "A*25:01": 0.02,
    "A*30:01": 0.02,
    "A*30:02": 0.02,
    "A*68:02": 0.02,
    "A*34:01": 0.01,
    "A*36:01": 0.01,
    "A*66:01": 0.01,
    "A*69:01": 0.01,
}

HLA_B_FREQ = {
    "B*07:02": 0.12,
    "B*08:01": 0.10,
    "B*44:02": 0.08,
    "B*15:01": 0.07,
    "B*35:01": 0.07,
    "B*40:01": 0.05,
    "B*51:01": 0.05,
    "B*44:03": 0.04,
    "B*18:01": 0.04,
    "B*57:01": 0.03,
    "B*27:05": 0.03,
    "B*14:02": 0.02,
    "B*38:01": 0.02,
    "B*39:01": 0.02,
    "B*52:01": 0.02,
    "B*13:02": 0.02,
    "B*55:01": 0.01,
    "B*58:01": 0.01,
    "B*49:01": 0.01,
    "B*56:01": 0.01,
}

HLA_C_FREQ = {
    "C*07:01": 0.16,
    "C*07:02": 0.14,
    "C*04:01": 0.10,
    "C*06:02": 0.08,
    "C*03:04": 0.07,
    "C*05:01": 0.06,
    "C*12:03": 0.05,
    "C*03:03": 0.04,
    "C*08:02": 0.04,
    "C*01:02": 0.03,
    "C*02:02": 0.03,
    "C*15:02": 0.03,
    "C*16:01": 0.02,
    "C*14:02": 0.02,
    "C*12:02": 0.02,
    "C*08:01": 0.01,
    "C*16:02": 0.01,
    "C*17:01": 0.01,
    "C*15:05": 0.01,
    "C*02:10": 0.01,
}

# Combined lookup for any allele
ALL_FREQ = {**HLA_A_FREQ, **HLA_B_FREQ, **HLA_C_FREQ}

# Population-specific frequency adjustments (multipliers relative to global)
# These capture the major deviations from global averages
POPULATION_ADJUSTMENTS = {
    "european": {
        "A*02:01": 1.10, "A*01:01": 1.30, "A*03:01": 1.20,
        "A*24:02": 0.70, "A*11:01": 0.60,
        "B*07:02": 1.15, "B*08:01": 1.40, "B*44:02": 1.20,
        "C*07:01": 1.10, "C*07:02": 1.15,
    },
    "east_asian": {
        "A*02:01": 0.90, "A*24:02": 1.60, "A*11:01": 1.80,
        "A*01:01": 0.30, "A*03:01": 0.40,
        "B*40:01": 1.80, "B*51:01": 1.40, "B*15:01": 1.30,
        "C*03:04": 1.40, "C*07:02": 1.20,
    },
    "african": {
        "A*02:01": 0.60, "A*23:01": 2.50, "A*30:01": 2.50,
        "A*68:02": 2.50, "A*01:01": 0.50,
        "B*58:01": 3.00, "B*57:01": 1.50, "B*53:01": 3.00,
        "C*06:02": 1.50, "C*04:01": 1.40,
    },
    "south_asian": {
        "A*02:01": 0.85, "A*11:01": 1.50, "A*24:02": 1.30,
        "A*33:01": 2.00, "A*01:01": 0.90,
        "B*40:01": 1.30, "B*35:01": 1.20, "B*51:01": 1.30,
        "C*07:02": 1.10, "C*04:01": 1.20,
    },
    "hispanic": {
        "A*02:01": 1.15, "A*24:02": 1.20, "A*68:01": 1.40,
        "A*01:01": 0.80, "A*31:01": 1.50,
        "B*35:01": 1.40, "B*39:01": 1.50, "B*07:02": 0.90,
        "C*07:02": 1.10, "C*04:01": 1.20,
    },
}


def normalize_allele(allele: str) -> str:
    """Normalize an HLA allele name to standard format (e.g., A*02:01).

    Handles: "HLA-A*02:01", "A*02:01", "A*0201", "A2", "HLA-A2"
    """
    allele = allele.strip().upper()

    # Strip "HLA-" prefix
    allele = re.sub(r'^HLA-', '', allele)

    # Full 4-digit with colon: A*02:01
    m = re.match(r'^([ABC])\*(\d{2}):(\d{2,3})$', allele)
    if m:
        return f"{m.group(1)}*{m.group(2)}:{m.group(3)}"

    # 4-digit without colon: A*0201
    m = re.match(r'^([ABC])\*(\d{2})(\d{2,3})$', allele)
    if m:
        return f"{m.group(1)}*{m.group(2)}:{m.group(3)}"

    # Serological shorthand: A2, B7, C4 (map to most common 4-digit)
    SERO_MAP = {
        "A1": "A*01:01", "A2": "A*02:01", "A3": "A*03:01",
        "A11": "A*11:01", "A23": "A*23:01", "A24": "A*24:02",
        "A25": "A*25:01", "A26": "A*26:01", "A29": "A*29:02",
        "A30": "A*30:01", "A31": "A*31:01", "A32": "A*32:01",
        "A33": "A*33:01", "A34": "A*34:01", "A36": "A*36:01",
        "A43": "A*43:01", "A66": "A*66:01", "A68": "A*68:01",
        "A69": "A*69:01",
        "B7": "B*07:02", "B8": "B*08:01", "B13": "B*13:02",
        "B14": "B*14:02", "B15": "B*15:01", "B18": "B*18:01",
        "B27": "B*27:05", "B35": "B*35:01", "B37": "B*37:01",
        "B38": "B*38:01", "B39": "B*39:01", "B40": "B*40:01",
        "B41": "B*41:01", "B42": "B*42:01", "B44": "B*44:02",
        "B45": "B*45:01", "B46": "B*46:01", "B47": "B*47:01",
        "B48": "B*48:01", "B49": "B*49:01", "B50": "B*50:01",
        "B51": "B*51:01", "B52": "B*52:01", "B53": "B*53:01",
        "B54": "B*54:01", "B55": "B*55:01", "B56": "B*56:01",
        "B57": "B*57:01", "B58": "B*58:01",
        "C1": "C*01:02", "C2": "C*02:02", "C3": "C*03:04",
        "C4": "C*04:01", "C5": "C*05:01", "C6": "C*06:02",
        "C7": "C*07:01", "C8": "C*08:02", "C12": "C*12:03",
        "C14": "C*14:02", "C15": "C*15:02", "C16": "C*16:01",
        "C17": "C*17:01",
    }
    m = re.match(r'^([ABC])(\d+)$', allele)
    if m:
        key = f"{m.group(1)}{m.group(2)}"
        if key in SERO_MAP:
            return SERO_MAP[key]

    # If nothing matched, return as-is (caller can validate)
    return allele


@dataclass
class HLAProfile:
    """A patient's HLA class I profile (6 alleles: 2 each of A, B, C).

    Humans inherit one allele of each gene from each parent, giving
    2x HLA-A, 2x HLA-B, 2x HLA-C = 6 total MHC class I molecules.
    """
    hla_a: list[str] = field(default_factory=lambda: ["A*02:01", "A*02:01"])
    hla_b: list[str] = field(default_factory=lambda: ["B*07:02", "B*07:02"])
    hla_c: list[str] = field(default_factory=lambda: ["C*07:01", "C*07:01"])

    def __post_init__(self):
        """Normalize allele names and validate."""
        self.hla_a = [normalize_allele(a) for a in self.hla_a]
        self.hla_b = [normalize_allele(a) for a in self.hla_b]
        self.hla_c = [normalize_allele(a) for a in self.hla_c]

        if len(self.hla_a) != 2:
            raise ValueError(f"Expected 2 HLA-A alleles, got {len(self.hla_a)}")
        if len(self.hla_b) != 2:
            raise ValueError(f"Expected 2 HLA-B alleles, got {len(self.hla_b)}")
        if len(self.hla_c) != 2:
            raise ValueError(f"Expected 2 HLA-C alleles, got {len(self.hla_c)}")

    @property
    def all_alleles(self) -> list[str]:
        """Return all 6 alleles."""
        return self.hla_a + self.hla_b + self.hla_c

    @property
    def unique_alleles(self) -> set[str]:
        """Return unique alleles (homozygous loci collapse to 1)."""
        return set(self.all_alleles)

    def alleles_for_locus(self, locus: str) -> list[str]:
        """Get alleles for a specific locus ('A', 'B', or 'C')."""
        locus = locus.upper()
        if locus == "A":
            return self.hla_a
        elif locus == "B":
            return self.hla_b
        elif locus == "C":
            return self.hla_c
        raise ValueError(f"Unknown locus: {locus}")


# ── Default profiles for common populations ──

DEFAULT_PROFILES = {
    "generic": HLAProfile(
        hla_a=["A*02:01", "A*01:01"],
        hla_b=["B*07:02", "B*08:01"],
        hla_c=["C*07:01", "C*07:02"],
    ),
    "european_common": HLAProfile(
        hla_a=["A*02:01", "A*01:01"],
        hla_b=["B*08:01", "B*44:02"],
        hla_c=["C*07:01", "C*05:01"],
    ),
    "east_asian_common": HLAProfile(
        hla_a=["A*24:02", "A*11:01"],
        hla_b=["B*40:01", "B*51:01"],
        hla_c=["C*07:02", "C*03:04"],
    ),
    "african_common": HLAProfile(
        hla_a=["A*23:01", "A*30:01"],
        hla_b=["B*58:01", "B*57:01"],
        hla_c=["C*06:02", "C*04:01"],
    ),
    "south_asian_common": HLAProfile(
        hla_a=["A*11:01", "A*24:02"],
        hla_b=["B*40:01", "B*35:01"],
        hla_c=["C*07:02", "C*04:01"],
    ),
    "hispanic_common": HLAProfile(
        hla_a=["A*02:01", "A*24:02"],
        hla_b=["B*35:01", "B*39:01"],
        hla_c=["C*07:02", "C*04:01"],
    ),
}


def parse_hla_input(text: str) -> list[str]:
    """Parse HLA allele strings from free-text input.

    Handles comma-separated, space-separated, newline-separated alleles
    in any common format. Returns normalized allele names.

    Examples:
        "A*02:01, B*07:02, C*07:01"
        "HLA-A*02:01 HLA-B*07:02"
        "A2, A3, B7, B44, C7, C5"
        "A*0201\\nB*0702\\nC*0701"
    """
    # Split on commas, semicolons, whitespace, newlines
    tokens = re.split(r'[,;\s]+', text.strip())

    alleles = []
    for token in tokens:
        token = token.strip()
        if not token:
            continue

        # Skip common words that aren't alleles
        if token.lower() in ("hla", "type", "typing", "class", "i", "ii", "and", "or"):
            continue

        # Check if it looks like an HLA allele
        if re.match(r'^(HLA-)?[ABC][\*\d]', token, re.IGNORECASE):
            alleles.append(normalize_allele(token))

    return alleles


def get_allele_frequency(allele: str, population: str = "global") -> float:
    """Get the frequency of an HLA allele in a population.

    Args:
        allele: Normalized allele name (e.g., "A*02:01")
        population: "global", "european", "east_asian", "african",
                    "south_asian", or "hispanic"

    Returns:
        Frequency as a decimal (0.0 to 1.0). Returns 0.001 for unknown alleles
        (rare but not impossible).
    """
    allele = normalize_allele(allele)
    base_freq = ALL_FREQ.get(allele, 0.001)

    if population == "global":
        return base_freq

    adjustments = POPULATION_ADJUSTMENTS.get(population, {})
    multiplier = adjustments.get(allele, 1.0)
    adjusted = base_freq * multiplier

    # Clamp to valid range
    return min(adjusted, 0.99)


def population_coverage(alleles: list[str], population: str = "global") -> float:
    """Estimate what fraction of a population has at least one of these alleles.

    Uses the inclusion-exclusion principle on allele frequencies. Since
    each person has 6 HLA class I alleles, the probability that none of
    their alleles match any in our set decreases with each additional
    allele we cover.

    This is an approximation -- it treats allele presence as independent
    events (which isn't perfectly true due to linkage disequilibrium).

    Args:
        alleles: List of HLA alleles the vaccine targets
        population: Population for frequency lookup

    Returns:
        Estimated fraction of population covered (0.0 to 1.0)
    """
    alleles = [normalize_allele(a) for a in alleles]

    # Group by locus
    a_alleles = [a for a in alleles if a.startswith("A*")]
    b_alleles = [a for a in alleles if a.startswith("B*")]
    c_alleles = [a for a in alleles if a.startswith("C*")]

    def prob_no_match_at_locus(locus_alleles: list[str]) -> float:
        """Probability that neither of a person's two alleles at this locus
        matches any in our target set.

        For each locus, a person has 2 alleles drawn (roughly) from the
        population frequency distribution. The probability that a single
        draw does NOT match any target allele is (1 - sum_of_target_freqs).
        For 2 independent draws: (1 - sum)^2.
        """
        if not locus_alleles:
            return 1.0  # no alleles targeted at this locus

        total_freq = sum(get_allele_frequency(a, population) for a in set(locus_alleles))
        # Clamp: can't cover more than 100% of a locus
        total_freq = min(total_freq, 0.99)
        # Prob(neither allele matches) = (1 - freq)^2
        return (1.0 - total_freq) ** 2

    # Probability of no match at ANY locus = product across loci
    # (person must fail all three loci to be uncovered)
    prob_uncovered = (
        prob_no_match_at_locus(a_alleles)
        * prob_no_match_at_locus(b_alleles)
        * prob_no_match_at_locus(c_alleles)
    )

    return 1.0 - prob_uncovered


def get_common_alleles(population: str = "global", top_n: int = 6) -> list[str]:
    """Return the most common HLA alleles for a population.

    Selects the top alleles balanced across all three loci (2 per locus by
    default when top_n=6), which gives the broadest population coverage.

    Args:
        population: "global", "european", "east_asian", "african",
                    "south_asian", or "hispanic"
        top_n: Number of alleles to return (distributed across loci)

    Returns:
        List of allele names sorted by frequency (descending)
    """
    # Score all alleles for this population
    scored = []
    for allele in ALL_FREQ:
        freq = get_allele_frequency(allele, population)
        scored.append((allele, freq))

    scored.sort(key=lambda x: x[1], reverse=True)

    # Balanced selection: distribute across loci
    per_locus = max(top_n // 3, 1)
    remainder = top_n - per_locus * 3

    selected = []
    for locus_prefix, freq_dict in [("A*", HLA_A_FREQ), ("B*", HLA_B_FREQ), ("C*", HLA_C_FREQ)]:
        locus_alleles = [(a, f) for a, f in scored if a.startswith(locus_prefix)]
        take = per_locus + (1 if remainder > 0 else 0)
        remainder -= 1 if remainder > 0 else 0
        selected.extend([a for a, _ in locus_alleles[:take]])

    return selected


def coverage_by_population(alleles: list[str]) -> dict[str, float]:
    """Estimate coverage across all major populations.

    Args:
        alleles: List of HLA alleles

    Returns:
        Dict mapping population name to coverage fraction
    """
    populations = ["global", "european", "east_asian", "african", "south_asian", "hispanic"]
    return {pop: population_coverage(alleles, pop) for pop in populations}


if __name__ == "__main__":
    # Demo
    print("=== HLA Typing Module ===\n")

    # Parse various input formats
    inputs = [
        "A*02:01, A*01:01, B*07:02, B*08:01, C*07:01, C*07:02",
        "HLA-A*0201 HLA-B*0702 HLA-C*0701",
        "A2, A3, B7, B44, C7, C5",
    ]
    for text in inputs:
        parsed = parse_hla_input(text)
        print(f"Input:  {text}")
        print(f"Parsed: {parsed}\n")

    # Default profiles
    print("--- Default Profiles ---")
    for name, profile in DEFAULT_PROFILES.items():
        cov = population_coverage(profile.all_alleles)
        print(f"  {name:25s} alleles={profile.all_alleles}  coverage={cov:.1%}")

    # Common alleles per population
    print("\n--- Most Common Alleles by Population ---")
    for pop in ["global", "european", "east_asian", "african"]:
        alleles = get_common_alleles(pop, top_n=6)
        cov = population_coverage(alleles, pop)
        print(f"  {pop:15s} {alleles}  coverage={cov:.1%}")

    # Coverage report for a multi-allele vaccine
    print("\n--- Coverage Report for A*02:01 + A*24:02 + B*07:02 + B*44:02 + C*07:01 + C*04:01 ---")
    alleles = ["A*02:01", "A*24:02", "B*07:02", "B*44:02", "C*07:01", "C*04:01"]
    for pop, cov in coverage_by_population(alleles).items():
        print(f"  {pop:15s} {cov:.1%}")
