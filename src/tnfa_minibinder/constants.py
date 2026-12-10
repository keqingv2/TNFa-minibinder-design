"""Target measurements and competition rules."""

from __future__ import annotations

UNIPROT_HUMAN = "P01375"
UNIPROT_MOUSE = "P06804"
PDB_TARGET = "1TNF"  # Human apo TNF-alpha, 2.6 Å
PDB_EPITOPE = "3ALQ"  # TNF–TNFR2 complex, 3.0 Å
PDB_MOUSE = "2TNF"  # Mouse TNF-alpha, 1.4 Å
PDB_FAB_ADALIMUMAB = "3WD5"
PDB_FAB_INFLIXIMAB = "4G3Y"

# Chains A and C share a receptor-binding groove.
TARGET_CHAINS = ("A", "C")

# 1TNF lacks coordinates for residues 1–5.
MODELLED_RANGE = (6, 157)
RESIDUES_PER_CHAIN = 152
CROP_ATOMS = 2368
CROP_RESIDUES = 304

# Add this offset to mature PDB positions to get UniProt numbering.
UNIPROT_OFFSET = 76

PAIRING_DISTANCES_A = {
    ("A33", "C87"): 13.5,
    ("A33", "B87"): 45.2,
}

# CA RMSD in Å relative to 1TNF chain A.
SUPERPOSITION_RMSD_A = {
    PDB_FAB_ADALIMUMAB: 0.689,
    PDB_FAB_INFLIXIMAB: 0.754,
    PDB_MOUSE: 0.802,
    PDB_EPITOPE: 0.653,
}

# Each group lies on a different protomer in 3ALQ.
TNFR2_GROUP_32 = (20, 21, 23, 31, 32, 33, 113, 115, 143, 144, 145, 146, 149)
TNFR2_GROUP_86 = (71, 73, 75, 77, 85, 86, 87, 88, 89, 90, 91, 92, 97, 128)

HOTSPOTS = ("A33", "C86", "C87", "C88")

# Contacts within 4 Å in each native Fab complex.
FAB_NATIVE_CONTACTS = {
    PDB_FAB_ADALIMUMAB: (
        20, 21, 23, 65, 66, 67, 110, 111, 113, 115,
        140, 141, 143, 144, 145, 146, 147,
    ),
    PDB_FAB_INFLIXIMAB: (
        67, 70, 71, 73, 75, 77, 97, 105, 107, 108, 109, 110, 111,
        137, 138, 139, 140, 141,
    ),
}
FAB_SHARED_CONTACTS = (67, 110, 111, 140, 141)

# Receptor site reported for 2E7A.
RECEPTOR_SITE_STRETCH = (84, 85, 86, 87, 88, 89)

# Counts from the structural alignment of 2TNF to 1TNF.
MOUSE_ALIGNED_POSITIONS = 148
MOUSE_IDENTICAL_POSITIONS = 119
MOUSE_IDENTITY = MOUSE_IDENTICAL_POSITIONS / MOUSE_ALIGNED_POSITIONS

# Mouse chain A skips residue 73.
MOUSE_DELETION = 73

# 1TNF differs from UniProt at residue 143.
COORDINATE_CONFLICT = {"position": 143, "coordinates": "L", "consensus": "D"}

# Apply the correction only to the verifier sequence.
VERIFIER_SUBSTITUTION = (143, "D")

# Residues near clashes or angle outliers in 1TNF.
VALIDATION_FLAGGED = (138, 140, 146, 149, 152)

PH_PERMISSIVE = 7.4
PH_RESTRICTIVE = 6.0
PH_ADDRESSED = False

INTRINSIC_PKA_HIS = 6.4
PH_SWITCH_GROUP = "32-group"

LENGTH_RANGE = (10, 250)  # Per chain
MINIBINDER_RANGE = (40, 100)
MAX_DESIGNS = 20
# The upload schema uses single_chain for minibinders.
MOLECULE_CLASSES = ("single_chain", "nanobody", "scfv", "fab_kappa", "fab_lambda")
MOLECULE_CLASS = "single_chain"
DE_NOVO_ONLY = True

DESIGNS_GENERATED = 160
BACKBONES_GENERATED = 40
DESIGNS_MEETING_BAR = 0
THRESHOLDS_RELAXED = False
