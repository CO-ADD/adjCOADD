#!/usr/bin/env python3
"""
smiles2dative.py - validate metal-complex SMILES and rewrite them with dative bonds.

  python smiles2dative.py "O=C(O[Eu]...)...O.O"
  python smiles2dative.py input.csv --column smiles --out checked.csv
  options: --no-attach   add no assumed bonds (solvent, '.' ligands, C^N chelates)

Convention: every metal-ligand bond becomes ligand->metal. Anionic donors get a
negative charge and the metal gets the matching positive charge (ionic model).
The total charge of the input is preserved.
"""
import argparse
import csv
import itertools
import sys

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
PT = Chem.GetPeriodicTable()

# s-, d-, p-block metals, lanthanides and actinides
METALS = {3, 4, 11, 12, 13, 19, 20, *range(21, 32), *range(37, 51),
          *range(55, 85), *range(87, 104)}
LANTHANIDES, ACTINIDES = set(range(57, 72)), set(range(89, 104))

OX = {"Ti": (2, 3, 4), "V": (2, 3, 4, 5), "Cr": (0, 2, 3, 6), "Mn": (0, 1, 2, 3, 4, 7),
      "Fe": (0, 2, 3), "Co": (0, 1, 2, 3), "Ni": (0, 2), "Cu": (1, 2), "Zn": (2,),
      "Zr": (4,), "Mo": (0, 2, 4, 5, 6), "Ru": (0, 2, 3, 4), "Rh": (1, 3),
      "Pd": (0, 2, 4), "Ag": (1, 2), "W": (0, 4, 6), "Re": (1, 3, 5, 7),
      "Os": (0, 2, 3, 4, 8), "Ir": (1, 3, 4), "Pt": (0, 2, 4), "Au": (1, 3),
      "Eu": (2, 3), "Sm": (2, 3), "Yb": (2, 3), "Ce": (3, 4), "Tb": (3, 4)}

VALENCE = {"B": 3, "C": 4, "N": 3, "O": 2, "F": 1, "Si": 4, "P": 3, "S": 2,
           "Cl": 1, "As": 3, "Se": 2, "Br": 1, "Te": 2, "I": 1, "H": 1}

# ligands written after a '.', with the donor atom(s) = the listed match positions
FREE_LIGANDS = [   # (name, SMARTS, donor positions)
    ("bipy/phen", "[nX2]:c-,:c:[nX2]", (0, 3)),
    ("water", "[OX2H2]", (0,)),
    ("hydroxide", "[OX1H1-]", (0,)),
    ("ammonia", "[NX3H3]", (0,)),
    ("alcohol", "[OX2H1][CX4]", (0,)),
    ("DMSO", "[OX1]=,-[SX3]([CH3])[CH3]", (0,)),
    ("DMF", "[OX1]=[CH1]N([CH3])[CH3]", (0,)),
    ("phosphine oxide", "[OX1]=,-[PX4]", (0,)),
    ("THF", "[OX2]1CCCC1", (0,)),
    ("pyridine", "[nX2]1ccccc1", (0,)),
    ("acetonitrile", "[NX1]#C[CH3]", (0,)),
    ("carboxylate", "[OX1-]C=O", (0,)),
    ("halide", "[F-,Cl-,Br-,I-]", (0,)),
]


# Chelate rules: :1 = donor already bound, :2 = metal, :3 = donor to be added.
# "~" is needed because the metal bond is dative. Order = priority (specific first).
BIDENTATE_RULES = [
    ("picolinate", "[OX2:1](~[*:2])[CX3](=[OX1])c1[nX2:3]cccc1"),
    ("amino_acidate", "[OX2:1](~[*:2])[CX3](=[OX1])[CX4][NX3H2:3]"),
    ("beta_diketonate", "[OX2:1](~[*:2])[CX3]=[CX3][CX3]=[OX1:3]"),
    ("salicylaldehyde", "[OX2:1](~[*:2])c1ccccc1[CX3]=[OX1:3]"),
    ("salicylaldimine", "[OX2:1](~[*:2])c1ccccc1[CX3]=[NX2:3]"),       # added
    ("quinolinolate", "[OX2:1](~[*:2])c1cccc2ccc[nX2:3]c12"),          # added
    ("bipyridine", "[nX3:1](~[*:2])1ccccc1-c2[nX2:3]cccc2"),
    ("phenanthroline", "[nX3:1](~[*:2])1cccc2ccc3ccc[nX2:3]c3c12"),
    ("ethylenediamine", "[NX4:1](~[*:2])[CX4][CX4][NX3H2:3]"),
    # four-membered chelates: only used if the metal is still short of ligands
    ("carboxylate", "[OX2:1](~[*:2])[CX3]=[OX1:3]"),
    ("nitrate", "[OX2:1](~[*:2])[NX3+](~[OX1])~[OX1:3]"),
    ("carbamate", "[OX2,SX2:1](~[*:2])[CX3]([NX3])=[OX1,SX1:3]"),
]
SMALL_BITE = {"carboxylate", "nitrate", "carbamate"}


def is_metal(atom):
    return atom.GetAtomicNum() in METALS


def max_cn(z):
    if z in LANTHANIDES or z in ACTINIDES:
        return 9
    return 4 if z in (29, 30, 46, 47, 78, 79) else 6


def cn_range(z):
    if z in LANTHANIDES or z in ACTINIDES:
        return 6, 12
    return (2, 12) if z in METALS else (1, 8)


def fix_special_carbons(mol):
    """CO / isocyanide / NHC written with a double bond or bare carbene."""
    for c in mol.GetAtoms():
        if c.GetSymbol() != "C" or c.GetFormalCharge() or c.GetTotalNumHs():
            continue
        mbonds = [b for b in c.GetBonds() if is_metal(b.GetOtherAtom(c))]
        if not mbonds:
            continue
        others = [b for b in c.GetBonds() if not is_metal(b.GetOtherAtom(c))]
        # M=C=O or M-C=O with no H -> [C-]#[O+]
        if len(others) == 1 and others[0].GetBondTypeAsDouble() >= 2:
            x = others[0].GetOtherAtom(c)
            if x.GetSymbol() in ("O", "N") and x.GetFormalCharge() == 0:
                others[0].SetBondType(Chem.BondType.TRIPLE)
                c.SetFormalCharge(-1)
                x.SetFormalCharge(1)
                for b in mbonds:
                    b.SetBondType(Chem.BondType.SINGLE)
        # N-heterocyclic carbene -> [C-]=[N+]
        elif (len(others) == 2 and all(b.GetBondType() == Chem.BondType.SINGLE
                                       and b.GetOtherAtom(c).GetSymbol() == "N"
                                       for b in others)):
            others[0].SetBondType(Chem.BondType.DOUBLE)
            others[0].GetOtherAtom(c).SetFormalCharge(1)
            c.SetFormalCharge(-1)
            for b in mbonds:
                b.SetBondType(Chem.BondType.SINGLE)


def fix_haptic_rings(mol):
    """
    eta5-Cp / eta6-arene drawn with one M-C bond per ring carbon (which leaves
    5-valent carbons or lost H). Rebuild each such ring as Cp(-) or a neutral arene.
    Returns ({ring atom indices}, {metal index: charge it gains}).
    """
    bare = Chem.RWMol(mol)           # ring search without the metal bonds
    for b in list(bare.GetBonds()):
        if is_metal(b.GetBeginAtom()) or is_metal(b.GetEndAtom()):
            bare.RemoveBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
    done, gained = set(), {}
    metals = [a for a in mol.GetAtoms() if is_metal(a)]
    for ring in Chem.GetSymmSSSR(bare):
        ring = list(ring)
        atoms = [mol.GetAtomWithIdx(i) for i in ring]
        if len(ring) not in (5, 6) or any(a.GetSymbol() != "C" for a in atoms):
            continue
        metal = next((m for m in metals if all(
            mol.GetBondBetweenAtoms(i, m.GetIdx()) for i in ring)), None)
        if metal is None:
            continue
        if done & set(ring):
            raise ValueError("fused pi-ligand (e.g. indenyl) is not supported")
        degree = [bare.GetAtomWithIdx(i).GetDegree() for i in ring]
        if max(degree) > 3:
            raise ValueError("sp3 carbon in a ring bonded to the metal by all atoms")
        for a, d in zip(atoms, degree):
            a.SetNumExplicitHs(3 - d)
            a.SetNoImplicit(True)
            a.SetFormalCharge(0)
            a.SetNumRadicalElectrons(0)
            a.SetIsAromatic(False)
        n = len(ring)
        first = 1 if n == 5 else 0   # Cp: atom 0 carries the negative charge
        for k in range(n):
            b = mol.GetBondBetweenAtoms(ring[k], ring[(k + 1) % n])
            double = k >= first and (k - first) % 2 == 0
            b.SetBondType(Chem.BondType.DOUBLE if double else Chem.BondType.SINGLE)
            b.SetIsAromatic(False)
        if n == 5:
            atoms[0].SetFormalCharge(-1)
            gained[metal.GetIdx()] = gained.get(metal.GetIdx(), 0) + 1
        done |= set(ring)
    return done, gained


def localise_charges(mol, skip=()):
    """Ionise metal-bound donors. Returns {metal index: charge it gains}."""
    gained = {a.GetIdx(): 0 for a in mol.GetAtoms() if is_metal(a)}
    for a in mol.GetAtoms():
        if is_metal(a) or a.GetIdx() in skip:
            continue
        mbonds = [b for b in a.GetBonds() if is_metal(b.GetOtherAtom(a))
                  and b.GetBondType() != Chem.BondType.DATIVE]
        if not mbonds or a.GetSymbol() not in VALENCE or a.GetFormalCharge():
            continue
        used = a.GetTotalNumHs() + sum(b.GetBondTypeAsDouble() for b in a.GetBonds()
                                       if not is_metal(b.GetOtherAtom(a))
                                       and b.GetBondType() != Chem.BondType.DATIVE)
        missing = int(VALENCE[a.GetSymbol()] - used)
        if a.GetSymbol() in ("P", "S") and used > VALENCE[a.GetSymbol()]:
            missing = 0
        if missing <= 0:
            continue                      # already a neutral donor
        a.SetFormalCharge(-missing)
        order = itertools.cycle([b.GetOtherAtomIdx(a.GetIdx()) for b in mbonds])
        for _ in range(missing):
            gained[next(order)] += 1
    return gained


def sanitise(mol, gained):
    """Sanitise; if aromatic donors (pyrrolide, Cp) fail, try making them anionic."""
    cands = [a.GetIdx() for a in mol.GetAtoms()
             if a.GetIsAromatic() and a.GetFormalCharge() == 0 and a.GetSymbol() in "NC"
             and any(is_metal(n) for n in a.GetNeighbors())]
    error = None
    for k in range(min(len(cands), 4) + 1):
        for combo in itertools.combinations(cands, k):
            trial = Chem.RWMol(mol)
            extra = dict(gained)
            for i in combo:
                a = trial.GetAtomWithIdx(i)
                a.SetFormalCharge(-1)
                m = next(n.GetIdx() for n in a.GetNeighbors() if is_metal(n))
                extra[m] += 1
            for m, q in extra.items():
                atom = trial.GetAtomWithIdx(m)
                atom.SetFormalCharge(atom.GetFormalCharge() + q)
            try:
                Chem.SanitizeMol(trial)
                return trial
            except Exception as e:
                error = error or e
    raise ValueError(f"ligand chemistry is invalid: {error}")


def make_dative(mol):
    for b in list(mol.GetBonds()):
        a, c = b.GetBeginAtom(), b.GetEndAtom()
        if is_metal(a) == is_metal(c):
            continue
        donor, metal = (c, a) if is_metal(a) else (a, c)
        i, j = donor.GetIdx(), metal.GetIdx()
        mol.RemoveBond(i, j)
        mol.AddBond(i, j, Chem.BondType.DATIVE)   # donor -> metal


def close_cyclometalated(mol, notes):
    """
    C^N / C^P ligands (ppy, phenyl-oxazoline, ...) are often written with only the
    M-C bond. Add the donor bond that closes a 5-membered metallacycle.
    """
    patt = Chem.MolFromSmarts("[c-]:c-,:[#6]=,:[#7X2+0]")
    for hit in mol.GetSubstructMatches(patt, uniquify=False):
        carbon, donor = mol.GetAtomWithIdx(hit[0]), hit[3]
        for metal in [n for n in carbon.GetNeighbors() if is_metal(n)]:
            m = metal.GetIdx()
            if (mol.GetBondBetweenAtoms(donor, m)
                    or any(is_metal(n) for n in mol.GetAtomWithIdx(donor).GetNeighbors())
                    or metal.GetDegree() >= max_cn(metal.GetAtomicNum())):
                continue
            mol.AddBond(donor, m, Chem.BondType.DATIVE)
            notes.append(f"closed C^N chelate ring on {metal.GetSymbol()} (assumed)")


def chelate_limit(z, small_bite):
    """Highest coordination number a chelate rule may build."""
    if z in LANTHANIDES or z in ACTINIDES:
        return 9
    if z in (46, 78):                       # Pd, Pt: square planar (II)
        return 4
    if z in (47, 79):                       # Ag, Au: no 4-ring chelates
        return 0 if small_bite else 4
    if small_bite and z in (29, 30):        # Cu, Zn
        return 4
    return 6


def close_chelates(mol, notes, small_bite):
    """Add the second donor bond of ligands written as monodentate."""
    for name, smarts in BIDENTATE_RULES:
        if (name in SMALL_BITE) != small_bite:
            continue
        patt = Chem.MolFromSmarts(smarts)
        pos = {a.GetAtomMapNum(): a.GetIdx() for a in patt.GetAtoms() if a.GetAtomMapNum()}
        for hit in mol.GetSubstructMatches(patt, uniquify=False, maxMatches=10000):
            d1, m, d2 = (hit[pos[k]] for k in (1, 2, 3))
            metal, first = mol.GetAtomWithIdx(m), mol.GetAtomWithIdx(d1)
            if not is_metal(metal) or any(
                    is_metal(n) for n in mol.GetAtomWithIdx(d2).GetNeighbors()):
                continue
            z = metal.GetAtomicNum()
            limit = chelate_limit(z, small_bite)
            # Pt(IV) is octahedral, unlike Pt(II)
            if z == 78 and metal.GetFormalCharge() == 4 and not small_bite:
                limit = 6
            if metal.GetDegree() >= limit:
                continue
            # one extra bond per anchoring donor and metal
            key = f"chelated_{m}"
            if first.HasProp(key):
                continue
            first.SetBoolProp(key, True)
            mol.AddBond(d2, m, Chem.BondType.DATIVE)
            notes.append(f"{name} chelate closed on {metal.GetSymbol()} (assumed)")


def attach_free_ligands(mol, notes):
    metals = [a.GetIdx() for a in mol.GetAtoms() if is_metal(a)]
    if len(metals) != 1:
        if len(Chem.GetMolFrags(mol)) > 1:
            notes.append("several metals: '.' fragments left unattached")
        return
    m = metals[0]
    metal = mol.GetAtomWithIdx(m)
    if metal.GetAtomicNum() in (3, 11, 19, 37, 55, 87):   # alkali metal salts
        return
    limit = max_cn(metal.GetAtomicNum())
    patterns = [(n, Chem.MolFromSmarts(s), p) for n, s, p in FREE_LIGANDS]
    for frag in Chem.GetMolFrags(mol):
        if m in frag:
            continue
        for name, patt, positions in patterns:
            hit = next((h for h in mol.GetSubstructMatches(patt)
                        if set(h) <= set(frag)), None)
            if hit is None:
                continue
            donors = [hit[p] for p in positions]
            charge = sum(mol.GetAtomWithIdx(i).GetFormalCharge() for i in frag)
            if charge < 0 and metal.GetFormalCharge() <= 0:
                break
            if metal.GetDegree() + len(donors) > limit:
                notes.append(f"{name} left unattached (coordination sphere full)")
            else:
                for d in donors:
                    mol.AddBond(d, m, Chem.BondType.DATIVE)
                notes.append(f"attached {name} to {metal.GetSymbol()} (assumed)")
            break
        else:
            notes.append("unrecognised '.' fragment left as counter-ion/solvate: "
                         + Chem.MolFragmentToSmiles(mol, frag))


def check_complex(smiles, attach=True, chelate=True):
    """Returns dict(status, smiles, notes, problems). status: VALID / CHECK / INVALID."""
    res = {"status": "INVALID", "smiles": "", "notes": [], "problems": []}
    raw = Chem.MolFromSmiles(smiles, sanitize=False)
    if raw is None:
        res["problems"].append("SMILES syntax error")
        return res
    if not any(is_metal(a) for a in raw.GetAtoms()):
        res["problems"].append("no metal atom")
        return res
    try:
        raw.UpdatePropertyCache(strict=False)
        mol = Chem.RWMol(raw)
        Chem.FastFindRings(mol)
        hapto, hapto_charge = fix_haptic_rings(mol)
        for a in mol.GetAtoms():           # freeze H counts before editing bonds
            if not is_metal(a) and a.GetIdx() not in hapto:
                a.SetNumExplicitHs(a.GetTotalNumHs())
            a.SetNoImplicit(True)
        mol.UpdatePropertyCache(strict=False)
        fix_special_carbons(mol)
        gained = localise_charges(mol, hapto)
        for m, q in hapto_charge.items():
            gained[m] += q
        if any(b.GetBeginAtomIdx() not in hapto
               and b.GetBeginAtom().GetSymbol() == b.GetEndAtom().GetSymbol() == "C"
               and any({x.GetIdx() for x in b.GetBeginAtom().GetNeighbors() if is_metal(x)}
                       & {y.GetIdx() for y in b.GetEndAtom().GetNeighbors() if is_metal(y)})
               for b in mol.GetBonds()):
            res["problems"].append("eta2/eta3 pi-ligand is not handled: check this one")
        make_dative(mol)
        mol = sanitise(mol, gained)
        chelate = chelate and attach
        Chem.SanitizeMol(mol)
        if attach:
            close_cyclometalated(mol, res["notes"])
        if chelate:                     # 5/6-rings before solvent
            close_chelates(mol, res["notes"], small_bite=False)
        if attach:
            attach_free_ligands(mol, res["notes"])
        if chelate:                     # ligands just attached, then 4-rings
            Chem.FastFindRings(mol)
            close_chelates(mol, res["notes"], small_bite=False)
            close_chelates(mol, res["notes"], small_bite=True)
        Chem.SanitizeMol(mol)
    except Exception as e:
        res["problems"].append(str(e))
        return res

    fatal = False
    for a in mol.GetAtoms():
        if not is_metal(a):
            bound = any(is_metal(n) for n in a.GetNeighbors())
            if bound and a.GetSymbol() == "N" and a.GetFormalCharge() > 0 \
                    and a.GetTotalDegree() >= 5:
                res["problems"].append("quaternary N+ has no lone pair to donate")
                fatal = True
            if bound and a.GetSymbol() == "N" and a.GetFormalCharge() == -1 \
                    and a.GetTotalNumHs() == 2:
                res["problems"].append(
                    "NH2(-) amide read from SMILES; for an ammine write [NH3]")
            continue
        sym, q, z = a.GetSymbol(), a.GetFormalCharge(), a.GetAtomicNum()
        cn = a.GetDegree()
        res["notes"].append(f"{sym}: oxidation state {q:+d}, coordination number {cn}")
        if cn == 0:
            res["problems"].append(f"{sym} has no ligand bonded to it (salt, not complex)")
            fatal = True
        if not -4 <= q <= 8:
            fatal = True
        usual = OX.get(sym, (3,) if z in LANTHANIDES else None)
        if usual and q not in usual:
            res["problems"].append(f"unusual oxidation state {sym}({q:+d}); usual {usual}")
        lo, hi = cn_range(z)
        if cn and not lo <= cn <= hi:
            res["problems"].append(
                f"{sym} coordination number {cn} outside typical {lo}-{hi} "
                "(missing solvent, or bidentate/bridging ligands written as monodentate?)")
    total = Chem.GetFormalCharge(mol)
    if total:
        res["problems"].append(f"net charge {total:+d}: counter-ion missing?")

    out = Chem.MolToSmiles(mol)
    if Chem.MolFromSmiles(out) is None:
        res["problems"].append("output SMILES does not re-parse")
        fatal = True
    res["mol"] = mol
    res["smiles"] = out
    res["status"] = "INVALID" if fatal else "CHECK" if res["problems"] else "VALID"
    return res


