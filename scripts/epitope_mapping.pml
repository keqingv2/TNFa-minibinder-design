# Mature PDB numbering. Add 76 for UniProt P01375.
# 1TNF and 2TNF use chains A/B/C for human and mouse TNF, respectively.
# 3WD5 and 4G3Y use chains A and C for TNF, respectively, and H/L for Fab.
# 3ALQ uses A/B/C for TNF and R/S/T for TNFR2.
# Expand byres before filtering on CA to include side-chain contacts.

fetch 1TNF, async=0
fetch 2TNF, async=0
fetch 3WD5, async=0
fetch 4G3Y, async=0
fetch 3ALQ, async=0
remove solvent
remove organic

# Chain ranges

iterate first (1TNF and chain A and polymer.protein and name CA), print("1TNF A first", resi, resn)
iterate last  (1TNF and chain A and polymer.protein and name CA), print("1TNF A last ", resi, resn)
iterate first (3WD5 and chain A and name CA), print("3WD5 A first", resi, resn)
iterate first (4G3Y and chain C and name CA), print("4G3Y C first", resi, resn)
iterate first (3ALQ and chain A and name CA), print("3ALQ A first", resi, resn)
iterate first (2TNF and chain A and name CA), print("2TNF A first", resi, resn)
iterate last  (2TNF and chain A and name CA), print("2TNF A last ", resi, resn)

# Duplicate CA records can inflate residue counts.
python
for obj in ("1TNF", "2TNF", "3WD5", "4G3Y", "3ALQ"):
    for ch in cmd.get_chains(obj + " and polymer.protein"):
        rs = []
        cmd.iterate("%s and chain %s and polymer.protein and name CA" % (obj, ch),
                    "rs.append(int(resi))", space={"rs": rs})
        if rs:
            print("%-5s chain %s: %4d CA lines, %4d unique residues, range %d-%d"
                  % (obj, ch, len(rs), len(set(rs)), min(rs), max(rs)))
python end

# Align to 1TNF

align (3WD5 and polymer.protein and not chain H+L), (1TNF and chain A)
align (4G3Y and polymer.protein and chain C), (1TNF and chain A)
align (2TNF and chain A and polymer.protein), (1TNF and chain A and polymer.protein)
align (3ALQ and chain A and polymer.protein), (1TNF and chain A and polymer.protein)

# Antibody contacts after alignment to 1TNF

select c3_A, byres (1TNF and chain A within 4.0 of (3WD5 and chain H+L))
select c3_B, byres (1TNF and chain B within 4.0 of (3WD5 and chain H+L))
select c3_C, byres (1TNF and chain C within 4.0 of (3WD5 and chain H+L))
select c4_A, byres (1TNF and chain A within 4.0 of (4G3Y and chain H+L))
select c4_B, byres (1TNF and chain B within 4.0 of (4G3Y and chain H+L))
select c4_C, byres (1TNF and chain C within 4.0 of (4G3Y and chain H+L))

python
for name in ("c3_A", "c3_B", "c3_C", "c4_A", "c4_B", "c4_C"):
    out = []
    cmd.iterate("%s and name CA" % name, "out.append((int(resi), resn))", space={"out": out})
    print("%-5s %2d residues: %s" % (name, len(out),
          " ".join("%s%d" % (n, r) for r, n in sorted(out))))
python end

# Neighbouring chains come from the aligned trimer.

# Native antibody contacts

select nat_3WD5, byres (3WD5 and chain A within 4.0 of (3WD5 and chain H+L))
select nat_4G3Y, byres (4G3Y and chain C within 4.0 of (4G3Y and chain H+L))

python
for name in ("nat_3WD5", "nat_4G3Y"):
    out = []
    cmd.iterate("%s and name CA" % name, "out.append((int(resi), resn))", space={"out": out})
    print("%-9s %2d residues: %s" % (name, len(out),
          " ".join("%s%d" % (n, r) for r, n in sorted(out))))
python end

# Human–mouse conservation

align (2TNF and chain A and name CA), (1TNF and chain A and name CA), cycles=0, transform=0, object=aln_hm

python
from pymol import stored
three = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
         "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
         "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
         "TYR": "Y", "VAL": "V"}
groups = ["ILVM", "FYW", "KRH", "DE", "NQ", "ST", "AG"]

def similar(a, b):
    return any(a in g and b in g for g in groups)

rows = {}
for pair in cmd.get_raw_alignment("aln_hm"):
    info = {}
    for obj, idx in pair:
        stored.x = None
        cmd.iterate("(%s) and index %d" % (obj, idx), "stored.x = (resi, resn)")
        info[obj.upper()] = stored.x
    (hr, hn), (mr, mn) = info["1TNF"], info["2TNF"]
    rows[int(hr)] = (hn, mr, mn)

ident = sum(1 for v in rows.values() if v[0] == v[2])
print("aligned: %d  identical: %d  percent: %.1f" % (len(rows), ident, 100.0 * ident / len(rows)))

cands = [20, 21, 23, 31, 32, 33, 65, 66, 67, 70, 71, 73, 75, 77, 79,
         84, 85, 86, 87, 88, 89, 90, 91, 92, 97, 105, 107, 108, 109, 110, 111,
         112, 113, 115, 128, 137, 138, 139, 140, 141, 143, 144, 145, 146, 147, 149]
for r in cands:
    if r in rows:
        hn, mr, mn = rows[r]
        tag = ("IDENTICAL" if hn == mn else
               "similar" if similar(three[hn], three[mn]) else "DIFFERENT")
        print("%3d %s -> %3s %s  %s" % (r, hn, mr, mn, tag))
    else:
        print("%3d not aligned" % r)
python end

# Check residue 143 against the other structures.

iterate (1TNF and chain A and resi 140-145 and name CA), print("1TNF ", resi, resn)
iterate (2TNF and chain A and resi 140-145 and name CA), print("2TNF ", resi, resn)
iterate (3WD5 and chain A and resi 142-143 and name CA), print("3WD5 ", resi, resn)
iterate (4G3Y and chain C and resi 142-143 and name CA), print("4G3Y ", resi, resn)

# Solvent exposure in the free trimer

python
cmd.set("dot_solvent", 1)
cmd.set("dot_density", 4)
sasa = cmd.get_sasa_relative("1TNF and polymer.protein")
names = {}
cmd.iterate("1TNF and name CA", "names[(chain, int(resi))] = resn", space={"names": names})
want = [33, 67, 79, 84, 85, 86, 87, 88, 89, 92, 110, 112, 141, 146]
# Keys are (object, segment, chain, resi).
for k in sorted(sasa, key=lambda k: (int(k[3]), k[2])):
    r = int(k[3])
    if r in want:
        print("%3d %s chain %s  %5.1f%% exposed" % (r, names.get((k[2], r), "?"), k[2], sasa[k] * 100))
python end

# Fab contacts at the receptor site

python
for ch in "ABC":
    for r in list(range(84, 90)) + [67, 110]:      # Positive controls at 67 and 110
        out = []
        for obj in ("3WD5", "4G3Y"):
            marks = []
            for cut in (4.0, 6.0, 8.0):
                n = cmd.count_atoms("(1TNF and chain %s and resi %d) within %.1f of (%s and chain H+L)"
                                    % (ch, r, cut, obj))
                marks.append("yes" if n else "no")
            out.append("%s %s" % (obj, "/".join(marks)))
        print("%s %3d  %s" % (ch, r, " | ".join(out)))
python end

# Hotspot distances

python
import itertools

def dd(c1, r1, c2, r2):
    return cmd.get_distance("1TNF and chain %s and resi %d and name CA" % (c1, r1),
                            "1TNF and chain %s and resi %d and name CA" % (c2, r2))

print("--- chosen hotspot set: A33, C86, C87, C88")
hot = [("A", 33), ("C", 86), ("C", 87), ("C", 88)]
for (c1, r1), (c2, r2) in itertools.combinations(hot, 2):
    print("%s%d - %s%d: %.1f A" % (c1, r1, c2, r2, dd(c1, r1, c2, r2)))

print("--- which neighbour forms the groove with chain C")
print("A33 - C87: %.1f A" % dd("A", 33, "C", 87))
print("A33 - B87: %.1f A" % dd("A", 33, "B", 87))

print("--- rejected: antibody-supported set vs the receptor-site patch")
for (c1, r1) in [("A", 67), ("A", 110), ("A", 141)]:
    for (c2, r2) in [("C", 87), ("C", 88)]:
        print("%s%d - %s%d: %.1f A" % (c1, r1, c2, r2, dd(c1, r1, c2, r2)))
python end

# Neighbours of C85–88

select patchB, 1TNF and chain C and resi 85-88
python
for n in "AB":
    wide, close = [], []
    cmd.iterate("(byres (1TNF and chain %s and polymer.protein) within 8.0 of patchB) and name CA" % n,
                "wide.append((int(resi), resn))", space={"wide": wide})
    cmd.iterate("(byres (1TNF and chain %s and polymer.protein) within 5.0 of patchB) and name CA" % n,
                "close.append(int(resi))", space={"close": close})
    print("chain %s: %d residues within 8 A, %d within 5 A of C85-88"
          % (n, len(wide), len(close)))
    for r, rn in sorted(wide):
        print("   %s %d %s%s" % (n, r, rn, "  (within 5 A)" if r in close else ""))
python end

# TNFR2 contacts use the chain IDs from 3ALQ.

python
chains = cmd.get_chains("3ALQ and polymer.protein")
print("3ALQ chains:", chains)
for rc in [c for c in chains if c not in "ABC"]:
    for tc in "ABC":
        out = []
        cmd.iterate("(byres ((3ALQ and polymer.protein and chain %s) within 4.0 of "
                    "(3ALQ and polymer.protein and chain %s))) and name CA" % (tc, rc),
                    "out.append((int(resi), resn))", space={"out": out})
        if out:
            print("receptor %s -> TNF %s : %s"
                  % (rc, tc, " ".join("%s%d" % (n, r) for r, n in sorted(out))))
python end

# Export only the cropped target to exclude aligned copies.

create target_AC, 1TNF and chain A+C and polymer.protein
save target_AC.pdb, target_AC

python
rs = {}
for ch in ("A", "C"):
    v = []
    cmd.iterate("target_AC and chain %s and name CA" % ch, "v.append(int(resi))", space={"v": v})
    rs[ch] = v
    print("target_AC chain %s: %d CA lines, %d unique, range %d-%d"
          % (ch, len(v), len(set(v)), min(v), max(v)))
print("total atoms:", cmd.count_atoms("target_AC"))
python end
