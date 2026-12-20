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
# (21-32 includes Ge, handled as a covalent metalloid below)
METALS = {3, 4, 11, 12, 13, 19, 20, *range(21, 33), *range(37, 51),
          *range(55, 85), *range(87, 104)}
LANTHANIDES, ACTINIDES = set(range(57, 72)), set(range(89, 104))

# usual oxidation states, MOST USUAL FIRST (the order is used to rank alternatives)
OX = {"Ti": (4, 3, 2), "V": (4, 5, 3, 2), "Cr": (3, 2, 6, 0), "Mn": (2, 3, 4, 7, 1, 0),
      "Fe": (2, 3, 0), "Co": (2, 3, 1, 0), "Ni": (2, 0), "Cu": (2, 1), "Zn": (2,),
      "Zr": (4,), "Mo": (6, 4, 2, 0, 5), "Ru": (2, 3, 0, 4), "Rh": (3, 1),
      "Pd": (2, 0, 4), "Ag": (1, 2), "W": (6, 4, 0, 2), "Re": (1, 5, 7, 3),
      "Os": (2, 3, 8, 0, 4), "Ir": (3, 1, 4), "Pt": (2, 4, 0), "Au": (1, 3),
      "Hg": (2, 1), "Cd": (2,), "Li": (1,), "Mg": (2,), "Ca": (2,), "Al": (3,),
      "Ga": (3, 1), "In": (3, 1), "Sn": (2, 4), "Pb": (2, 4), "Bi": (3, 5), "Ac": (3,),
      "Ge": (4, 2), "Eu": (3, 2), "Sm": (3, 2), "Yb": (3, 2), "Ce": (4, 3), "Tb": (3, 4)}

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


# metalloids keep ordinary covalent bonds; only neutral lone-pair donors are dative
METALLOIDS = {"Ge","Sn", "Sb", "Bi"}


def is_covalent(bond):
    """True for a normal Ge-C, Ge-H, Ge-O, Ge-Cl ... bond (within donor valence)."""
    a, x = bond.GetBeginAtom(), bond.GetEndAtom()
    if a.GetSymbol() not in METALLOIDS:
        a, x = x, a
    if (a.GetSymbol() not in METALLOIDS or is_metal(x) and x.GetSymbol() not in METALLOIDS
            or bond.GetBondType() == Chem.BondType.DATIVE or x.GetFormalCharge()
            or x.GetSymbol() not in VALENCE):
        return False
    if x.GetIsAromatic() and x.GetSymbol() == "N" and x.GetDegree() == 3 \
            and x.IsInRingSize(5):                     # N-germyl pyrrole, imidazole
        return True
    used = x.GetTotalNumHs() + sum(
        b.GetBondTypeAsDouble() for b in x.GetBonds()
        if (not is_metal(b.GetOtherAtom(x)) or b.GetOtherAtom(x).GetSymbol() in METALLOIDS)
        and b.GetBondType() != Chem.BondType.DATIVE)
    return used <= VALENCE[x.GetSymbol()]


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


NEUTRAL_VALENCES = {"N": (3,), "P": (3, 5), "S": (2, 4, 6), "O": (2,), "As": (3, 5),
                    "Se": (2, 4, 6)}
HALOGENS = {"F", "Cl", "Br", "I"}


def _used(atom):
    return atom.GetTotalNumHs() + sum(
        b.GetBondTypeAsDouble() for b in atom.GetBonds()
        if not is_metal(b.GetOtherAtom(atom)) and b.GetBondType() != Chem.BondType.DATIVE)


def repair_input(mol, notes):
    """
    Undo artefacts typical of SMILES exported from crystal-structure databases.
    Works on the raw (unsanitised) molecule, before hydrogen counts are frozen.
    Returns flags: charge_separated (donor+/metal- pairs found), new_anions.
    """
    flags = {"charge_separated": False, "new_anions": 0}
    mol.UpdatePropertyCache(strict=False)

    # [2Cl-] is an isotope label, but means "2 x Cl-"
    for a in list(mol.GetAtoms()):
        if (a.GetSymbol() in HALOGENS and 2 <= a.GetIsotope() <= 6 and a.GetDegree() == 0
                and a.GetFormalCharge()):
            n = a.GetIsotope()
            a.SetIsotope(0)
            for _ in range(n - 1):
                mol.AddAtom(Chem.Atom(a))
            notes.append(f"'[{n}{a.GetSymbol()}{'-' if a.GetFormalCharge() < 0 else '+'}]' read as "
                         f"{n} x {a.GetSymbol()} ion")

    # bridging halide written [IH]/[ClH] (H is an export artefact)
    for a in mol.GetAtoms():
        if (a.GetSymbol() in HALOGENS and a.GetTotalNumHs() and a.GetDegree() >= 1
                and any(is_metal(n) for n in a.GetNeighbors())):
            a.SetNumExplicitHs(0)
            a.SetNoImplicit(True)
            notes.append(f"removed spurious H on bridging {a.GetSymbol()}")
    mol.UpdatePropertyCache(strict=False)

    # delocalised carboxylate drawn [C](O-M)(O-M) with no C=O
    for c in mol.GetAtoms():
        if (c.GetSymbol() != "C" or c.GetFormalCharge() or c.GetIsAromatic()
                or not c.GetNoImplicit() or c.GetTotalNumHs() or c.GetDegree() != 3
                or any(is_metal(n) for n in c.GetNeighbors())):
            continue
        bonds = [b for b in c.GetBonds() if b.GetBondType() == Chem.BondType.SINGLE]
        chalc = [b for b in bonds if b.GetOtherAtom(c).GetSymbol() in ("O", "S")
                 and not b.GetOtherAtom(c).GetTotalNumHs()
                 and b.GetOtherAtom(c).GetDegree() <= 3
                 and all(x.GetBondType() == Chem.BondType.SINGLE
                         for x in b.GetOtherAtom(c).GetBonds())]
        if len(bonds) == 3 and len(chalc) >= 2:
            chalc[0].SetBondType(Chem.BondType.DOUBLE)
            notes.append("restored C=O/C=S in a delocalised carboxylate drawn without it")
    mol.UpdatePropertyCache(strict=False)

    # "M-C=O" with an implicit H is a carbonyl, not a formyl (a real formyl has [CH])
    for a in mol.GetAtoms():
        if (a.GetSymbol() == "C" and not a.GetNoImplicit() and a.GetFormalCharge() == 0
                and not a.GetIsAromatic()):
            nm = [n for n in a.GetNeighbors() if is_metal(n)]
            rest = [b for b in a.GetBonds() if not is_metal(b.GetOtherAtom(a))]
            if (nm and len(rest) == 1 and rest[0].GetBondType() == Chem.BondType.DOUBLE
                    and rest[0].GetOtherAtom(a).GetSymbol() == "O"):
                a.SetNumExplicitHs(0)
                a.SetNoImplicit(True)
                notes.append("M-C=O drawn with an implicit H read as carbonyl (CO)")
    mol.UpdatePropertyCache(strict=False)

    # oxonium-like bridging donor, e.g. mu-O+(aryl)(M)(M): really a bridging anion
    for a in mol.GetAtoms():
        sym = a.GetSymbol()
        if is_metal(a) or a.GetFormalCharge() != 1 or sym not in NEUTRAL_VALENCES:
            continue
        mb = [b for b in a.GetBonds() if is_metal(b.GetOtherAtom(a))
              and b.GetBondType() != Chem.BondType.DATIVE]
        used = round(_used(a))
        neutral = NEUTRAL_VALENCES[sym][0]
        if len(mb) >= 2 and used < neutral and used + len(mb) == neutral + 1:
            a.SetFormalCharge(used - neutral)
            flags["charge_separated"] = True
    mol.UpdatePropertyCache(strict=False)

    # donor+ / metal- written as a covalent bond  ->  neutral donor, dative bond
    for a in mol.GetAtoms():
        sym = a.GetSymbol()
        if (is_metal(a) or a.GetFormalCharge() <= 0 or sym not in NEUTRAL_VALENCES):
            continue
        mb = [b for b in a.GetBonds() if is_metal(b.GetOtherAtom(a))
              and b.GetBondType() != Chem.BondType.DATIVE]
        if mb and round(_used(a)) in NEUTRAL_VALENCES[sym]:
            a.SetFormalCharge(a.GetFormalCharge() - 1)
            m = mb[0].GetOtherAtom(a)
            if m.GetFormalCharge() < 0:
                m.SetFormalCharge(m.GetFormalCharge() + 1)
            flags["charge_separated"] = True
    if flags["charge_separated"]:
        notes.append("donor+/metal- charge-separated bonds converted to neutral donors "
                     "(metal charge recomputed)")
    mol.UpdatePropertyCache(strict=False)

    # free anions drawn as radicals: C([O])=O, [Cl]
    for a in mol.GetAtoms():
        if a.GetSymbol() in ({"O", "S"} | HALOGENS) and a.GetNoImplicit() and a.GetFormalCharge() == 0 and not a.GetTotalNumHs() \
                and not any(is_metal(n) for n in a.GetNeighbors()):
            deficit = VALENCE[a.GetSymbol()] - sum(
                b.GetBondTypeAsDouble() for b in a.GetBonds())
            if deficit == 1:
                a.SetFormalCharge(-1)
                flags["new_anions"] += 1
    if flags["new_anions"]:
        notes.append(f"{flags['new_anions']} free radical-drawn anion(s) set to -1")
    return flags


def fix_pi_ligands(mol, skip):
    """C=C / C#C bound to metal(s) through sigma bonds only (mu-alkyne, eta2-alkene)."""
    todo = []
    for b in mol.GetBonds():
        a, c = b.GetBeginAtom(), b.GetEndAtom()
        if (a.GetSymbol() != "C" or c.GetSymbol() != "C" or b.GetBondType() != Chem.BondType.SINGLE
                or a.GetIdx() in skip or c.GetIdx() in skip or a.GetFormalCharge()
                or c.GetFormalCharge() or a.GetIsAromatic() or c.GetIsAromatic()):
            continue
        ma = {n.GetIdx() for n in a.GetNeighbors() if is_metal(n)}
        mc = {n.GetIdx() for n in c.GetNeighbors() if is_metal(n)}
        if ma and ma == mc and len(ma) in (1, 2) and \
                _used(a) + len(ma) == 4 and _used(c) + len(ma) == 4:
            todo.append((b, len(ma)))
    for b, k in todo:
        b.SetBondType(Chem.BondType.DOUBLE if k == 1 else Chem.BondType.TRIPLE)
    return len(todo)


def fix_special_carbons(mol):
    """CO / isocyanide / NHC written with a double bond or bare carbene."""
    for c in mol.GetAtoms():
        if c.GetSymbol() != "C" or c.GetFormalCharge() or c.GetTotalNumHs():
            continue
        mbonds = [b for b in c.GetBonds() if is_metal(b.GetOtherAtom(c))]
        if not mbonds:
            continue
        others = [b for b in c.GetBonds() if not is_metal(b.GetOtherAtom(c))]
        # M-C#[O+] / M-C#[N+]R written covalently: neutral CO / isocyanide, no charge shift
        if (len(others) == 1 and others[0].GetBondTypeAsDouble() == 3
                and others[0].GetOtherAtom(c).GetFormalCharge() == 1):
            c.SetFormalCharge(-1)
            for b in mbonds:
                b.SetBondType(Chem.BondType.SINGLE)
        # M=C=O or M-C=O with no H -> [C-]#[O+]
        elif len(others) == 1 and others[0].GetBondTypeAsDouble() >= 2:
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
        if metal is None and len(ring) == 5:
            # sigma-bonded cyclopentadienyl (C5H5-M, one sp3 C): treat as eta5
            one = [m for m in metals
                   if sum(bool(mol.GetBondBetweenAtoms(i, m.GetIdx())) for i in ring) == 1]
            dbl = sum(mol.GetBondBetweenAtoms(ring[k], ring[(k + 1) % 5]).GetBondType()
                      == Chem.BondType.DOUBLE for k in range(5))
            if len(one) == 1 and dbl == 2 and not any(
                    mol.GetBondBetweenAtoms(i, one[0].GetIdx()) and any(
                        b.GetBondType() == Chem.BondType.DOUBLE
                        for b in mol.GetAtomWithIdx(i).GetBonds()) for i in ring):
                metal = one[0]
                for i in ring:
                    if not mol.GetBondBetweenAtoms(i, metal.GetIdx()):
                        mol.AddBond(i, metal.GetIdx(), Chem.BondType.SINGLE)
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
                  and b.GetBondType() != Chem.BondType.DATIVE and not is_covalent(b)]
        if not mbonds or a.GetSymbol() not in VALENCE or a.GetFormalCharge():
            continue
        used = a.GetTotalNumHs() + sum(b.GetBondTypeAsDouble() for b in a.GetBonds()
                                       if (not is_metal(b.GetOtherAtom(a)) or is_covalent(b))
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


def safe_sanitize(mol):
    """Sanitise, but allow hypervalent Ge (e.g. octahedral Ge with dative donors)."""
    mol.UpdatePropertyCache(strict=False)
    Chem.SanitizeMol(mol, Chem.SANITIZE_ALL ^ Chem.SANITIZE_PROPERTIES)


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
                safe_sanitize(trial)
                return trial
            except Exception as e:
                error = error or e
    raise ValueError(f"ligand chemistry is invalid: {error}")


def make_dative(mol):
    covalent = {b.GetIdx() for b in mol.GetBonds() if is_covalent(b)}  # decide first
    pairs = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
             for b in mol.GetBonds() if b.GetIdx() not in covalent]
    for x, y in pairs:
        a, c = mol.GetAtomWithIdx(x), mol.GetAtomWithIdx(y)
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
    if z == 47:                             # Ag(I): at most kappa-2
        return 2 if small_bite else 4
    if z == 79:                             # Au: no 4-ring chelates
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


# target coordination numbers: free ligands are attached only while the metal is below it
TARGET_CN = {"Ag": 2, "Au": 2, "Hg": 2, "Cu": 4, "Zn": 4, "Ni": 4, "Pd": 4, "Pt": 4, "Co": 4,
             "Mn": 4, "Ti": 4, "V": 4, "Cd": 4, "Li": 4, "Fe": 6, "Cr": 6, "Ru": 6, "Os": 6,
             "Rh": 6, "Ir": 6, "Re": 6, "Mo": 6, "W": 6}
NONCOORDINATING = [   # element counts of typical counter-ions
    {"B": 1, "F": 4}, {"P": 1, "F": 6}, {"Sb": 1, "F": 6}, {"As": 1, "F": 6},
    {"Cl": 1, "O": 4}, {"C": 1, "F": 3, "S": 1, "O": 3}, {"I": 1, "O": 4}]


def target_cn(z, sym):
    return 6 if z in LANTHANIDES or z in ACTINIDES else TARGET_CN.get(sym, 4)


def classify_donors(mol, frag):
    """[(rank, atom idx, kind)]: atoms of a free fragment able to bind a metal. Low rank = better."""
    out = []
    for i in frag:
        a = mol.GetAtomWithIdx(i)
        s, q, deg = a.GetSymbol(), a.GetFormalCharge(), a.GetDegree()
        nbr_pos = any(n.GetFormalCharge() > 0 for n in a.GetNeighbors())
        dbl = any(b.GetBondType() == Chem.BondType.DOUBLE for b in a.GetBonds())
        if q < 0 and s in ("F", "Cl", "Br", "I", "O", "S", "Se", "N", "C"):
            if s == "C" and nbr_pos:
                out.append((1, i, "carbonyl/isocyanide"))        # [C-]#[O+]
            elif not (s == "O" and nbr_pos and deg == 1 and
                      any(n.GetSymbol() in ("N", "Cl", "S") for n in a.GetNeighbors())
                      and False):
                out.append((0, i, "anion"))
        elif q == 0:
            if s == "P" and deg == 3:
                out.append((1, i, "phosphine"))
            elif s == "N" and a.GetIsAromatic() and deg == 2 and not a.GetTotalNumHs():
                out.append((2, i, "pyridine-type N"))
            elif s == "N" and deg == 2 and dbl and not a.GetIsAromatic():
                out.append((2, i, "imine N"))
            elif s == "N" and deg == 1 and a.GetTotalNumHs() == 0 and dbl is False \
                    and any(b.GetBondType() == Chem.BondType.TRIPLE for b in a.GetBonds()):
                out.append((4, i, "nitrile"))
            elif s == "N" and not a.GetIsAromatic() and a.GetTotalDegree() == 3 and not dbl \
                    and not any(b.GetBondType() == Chem.BondType.DOUBLE
                                for n in a.GetNeighbors() for b in n.GetBonds()):
                out.append((3, i, "amine N"))
            elif s == "S" and not a.GetIsAromatic() and (
                    (deg == 2 and not dbl) or (deg == 1 and dbl)):
                out.append((3, i, "thioether/thione S"))
            elif s == "O" and deg == 1 and dbl:
                out.append((4, i, "carbonyl-type O"))
            elif s == "O" and not a.GetIsAromatic() and a.GetTotalDegree() == 2 \
                    and len(frag) <= 8:
                out.append((5, i, "solvent O"))
    return out


def close_generic_chelates(mol, notes):
    """
    Fallback after BIDENTATE_RULES: a metal-bound donor D1 and an unbound neutral/anionic
    donor D2 of the same ligand that are 3 or 4 bonds apart (5- or 6-membered chelate ring).
    """
    lig = Chem.RWMol(mol)
    for b in list(lig.GetBonds()):
        if is_metal(b.GetBeginAtom()) or is_metal(b.GetEndAtom()):
            lig.RemoveBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
    dm = Chem.GetDistanceMatrix(lig)
    Chem.FastFindRings(mol)
    rings = [set(r) for r in mol.GetRingInfo().AtomRings()]
    bound_any = {a.GetIdx() for a in mol.GetAtoms()
                 if any(is_metal(n) for n in a.GetNeighbors()) and not is_metal(a)}
    for metal in [a for a in mol.GetAtoms() if is_metal(a) and a.GetSymbol() not in METALLOIDS]:
        m = metal.GetIdx()
        limit = chelate_limit(metal.GetAtomicNum(), False)
        d1s = [n.GetIdx() for n in metal.GetNeighbors() if not is_metal(n)]
        for d1 in d1s:
            if metal.GetDegree() >= limit:
                break
            cands = []
            for rank, d2, kind in classify_donors(mol, range(mol.GetNumAtoms())):
                if (d2 == d1 or d2 in bound_any or rank > 4 or kind == "nitrile"
                        or mol.GetAtomWithIdx(d2).GetSymbol() in ("F", "Cl", "Br", "I")
                        or not rigid_ok(lig, dm, d1, d2)
                        or any(d1 in r and d2 in r for r in rings)):
                    continue
                cands.append((dm[d1][d2], rank, d2, kind))
            if cands:
                _, _, d2, kind = min(cands)
                mol.AddBond(d2, m, Chem.BondType.DATIVE)
                bound_any.add(d2)
                notes.append(f"chelate closed on {metal.GetSymbol()} via {kind} (generic rule, assumed)")


def ring_systems(mol):
    """Atom index -> id of its fused/spiro ring system (None if not in a ring)."""
    parent = {}

    def find(x):
        while parent.setdefault(x, x) != x:
            x = parent[x]
        return x
    for ring in mol.GetRingInfo().AtomRings():
        for i in ring[1:]:
            parent[find(i)] = find(ring[0])
    return {i: find(i) for i in parent}


def rigid_ok(mol, dm, d1, d2):
    """3 or 4 bonds apart, and not across a rigid, fully aromatic fused system."""
    d = dm[d1][d2]
    if d not in (3.0, 4.0):
        return False
    if d == 4.0:
        path = Chem.GetShortestPath(mol, d1, d2)
        systems = ring_systems(mol)
        inner = path[:-1]
        if (all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in inner)
                and len({systems.get(i) for i in inner}) == 1 and None not in
                {systems.get(i) for i in inner}):
            return False
    return True


def attach_free_ligands(mol, notes):
    metals = [a.GetIdx() for a in mol.GetAtoms() if is_metal(a)
              and a.GetSymbol() not in METALLOIDS]
    if len(metals) > 1:       # only if exactly one metal is short of ligands
        short = [i for i in metals if mol.GetAtomWithIdx(i).GetDegree()
                 < target_cn(mol.GetAtomWithIdx(i).GetAtomicNum(),
                             mol.GetAtomWithIdx(i).GetSymbol())]
        if len(short) != 1:
            if len(Chem.GetMolFrags(mol)) > 1:
                notes.append("several under-coordinated metals: '.' fragments left unattached")
            return
        metals = short
    if len(metals) != 1:
        return
    m = metals[0]
    metal = mol.GetAtomWithIdx(m)
    z, sym = metal.GetAtomicNum(), metal.GetSymbol()
    if z in (3, 11, 19, 37, 55, 87):                       # alkali metal salts
        return
    limit, target = max_cn(z), target_cn(z, sym)
    frags = [f for f in Chem.GetMolFrags(mol) if m not in f
             and not any(is_metal(mol.GetAtomWithIdx(i)) for i in f)]

    def sort_key(frag):                                    # anions first, then by donor rank
        d = classify_donors(mol, frag)
        return (min((r for r, _, _ in d), default=9), len(frag))
    for frag in sorted(frags, key=sort_key):
        syms = {}
        for i in frag:
            syms[mol.GetAtomWithIdx(i).GetSymbol()] = syms.get(
                mol.GetAtomWithIdx(i).GetSymbol(), 0) + 1
        charge = sum(mol.GetAtomWithIdx(i).GetFormalCharge() for i in frag)
        desc = Chem.MolFragmentToSmiles(mol, frag)
        if syms in NONCOORDINATING or any(
                mol.GetAtomWithIdx(i).GetSymbol() == "B" and mol.GetAtomWithIdx(i).GetDegree() == 4
                for i in frag):
            notes.append(f"counter-ion {desc} left unbound")
            continue
        donors = classify_donors(mol, frag)
        if charge > 0 or not donors:
            notes.append(f"'.' fragment {desc} left unbound (cation or no donor atom)")
            continue
        cn = metal.GetDegree()
        if cn >= target:
            notes.append(f"{desc} left unbound (coordination number {cn} already reached)")
            continue
        dm = Chem.GetDistanceMatrix(mol)
        donors.sort()
        if charge < 0:                                     # anionic fragment: one anionic donor first
            first = next((d for d in donors if d[0] <= 1), None)
            if first is None:
                notes.append(f"anion {desc} left unbound (no donor atom)")
                continue
        else:
            first = donors[0]
        chosen = [first]
        grew = True
        while grew:                                        # extend along 5/6-ring chelates
            grew = False
            for rank, i, kind in donors:
                if i in {c[1] for c in chosen} or rank > 4:
                    continue
                if any(rigid_ok(mol, dm, c[1], i) for c in chosen):
                    chosen.append((rank, i, kind))
                    grew = True
        room = limit - cn
        chosen = chosen[:max(room, 0)]
        if not chosen:
            notes.append(f"{desc} left unbound (coordination sphere full)")
            continue
        for _, i, _ in chosen:
            mol.AddBond(i, m, Chem.BondType.DATIVE)
        kinds = ", ".join(sorted({k for _, _, k in chosen}))
        notes.append(f"attached {desc[:40]} to {sym} via {len(chosen)} donor(s) [{kinds}] (assumed)")


# ---------------------------------------------------------------- metal charges
def ox_list(sym, z):
    return OX.get(sym) or ((3,) if z in LANTHANIDES else None)


def best_states(syms, total):
    """Most usual oxidation states summing to total, or None."""
    lists = [ox_list(n, PT.GetAtomicNumber(n)) for n in syms]
    if any(l is None for l in lists) or len(syms) > 9:
        return None
    best = None
    for combo in itertools.product(*lists):
        if sum(combo) != total:
            continue
        score = (sum(l.index(c) for l, c in zip(lists, combo)), sum(c * c for c in combo))
        if best is None or score < best[0]:
            best = (score, combo)
    return best[1] if best else None


def finalise_metal_charges(mol, flags, notes):
    """Conserve charge but rebalance clusters; recompute charges for charge-separated input."""
    metals = [a for a in mol.GetAtoms() if is_metal(a)
              and not (a.GetSymbol() in METALLOIDS and a.GetFormalCharge() == 0)]
    if not metals:
        return
    if flags["charge_separated"]:
        names = [a.GetSymbol() for a in metals]
        ids = {a.GetIdx() for a in metals}
        rest = sum(a.GetFormalCharge() for a in mol.GetAtoms() if a.GetIdx() not in ids)
        for q in (0, 1, -1, 2, -2, 3, -3, 4, -4):
            states = best_states(names, q - rest)
            if states:
                for a, ox in zip(metals, states):
                    a.SetFormalCharge(ox)
                notes.append(f"metal charge recomputed: total charge {q:+d} assumed")
                return
        return
    unusual = [a for a in metals if ox_list(a.GetSymbol(), a.GetAtomicNum())
               and a.GetFormalCharge() not in ox_list(a.GetSymbol(), a.GetAtomicNum())]
    total = sum(a.GetFormalCharge() for a in mol.GetAtoms())
    if unusual and total != 0:        # try: complex + counter-ions neutral overall
        ids = {a.GetIdx() for a in metals}
        rest = sum(a.GetFormalCharge() for a in mol.GetAtoms() if a.GetIdx() not in ids)
        states = best_states([a.GetSymbol() for a in metals], -rest)
        if states:
            for a, ox in zip(metals, states):
                a.SetFormalCharge(ox)
            notes.append("unusual metal charge + unbalanced total: re-set assuming a neutral "
                         "overall system")
            return
    frag_of = {}
    for k, frag in enumerate(Chem.GetMolFrags(mol)):
        for i in frag:
            frag_of[i] = k
    groups = {}
    for a in metals:
        groups.setdefault(frag_of[a.GetIdx()], []).append(a)
    for grp in groups.values():
        names = [a.GetSymbol() for a in grp]
        lists = [ox_list(n, PT.GetAtomicNumber(n)) for n in names]
        if any(l is None for l in lists):
            continue
        if all(a.GetFormalCharge() in l for a, l in zip(grp, lists)):
            continue
        states = best_states(names, sum(a.GetFormalCharge() for a in grp))
        if states:
            for a, ox in zip(grp, states):
                a.SetFormalCharge(ox)
            notes.append("metal charges rebalanced over bridged metals: "
                         + ", ".join(f"{n}{o:+d}" for n, o in zip(names, states)))


def check_complex(smiles, attach=True, chelate=True):
    """Returns dict(status, smiles, notes, problems). status: VALID / CHECK / INVALID."""
    res = {"status": "INVALID", "smiles": "", "notes": [], "problems": []}
    raw = Chem.MolFromSmiles(smiles, sanitize=False)
    if raw is None:
        res["problems"].append("SMILES syntax error")
        return res
    raw = Chem.RWMol(raw)
    # [Ac] next to N/O/S is the acetyl abbreviation, not actinium
    for a in list(raw.GetAtoms()):
        if a.GetAtomicNum() == 89 and a.GetDegree() == 1 and \
                a.GetNeighbors()[0].GetSymbol() in ("N", "O", "S"):
            o, c = raw.AddAtom(Chem.Atom(8)), raw.AddAtom(Chem.Atom(6))
            raw.AddBond(a.GetIdx(), o, Chem.BondType.DOUBLE)
            raw.AddBond(a.GetIdx(), c, Chem.BondType.SINGLE)
            a.SetAtomicNum(6)
            a.SetNoImplicit(False)
            res["notes"].append("'Ac' read as acetyl (not actinium)")
    if not any(is_metal(a) for a in raw.GetAtoms()):
        res["problems"].append("no metal atom" + (" (the 'Ac' was an acetyl group)"
                                                 if res["notes"] else ""))
        return res
    try:
        raw.UpdatePropertyCache(strict=False)
        mol = Chem.RWMol(raw)
        flags = repair_input(mol, res["notes"])
        Chem.FastFindRings(mol)
        hapto, hapto_charge = fix_haptic_rings(mol)
        for a in mol.GetAtoms():           # freeze H counts before editing bonds
            if not is_metal(a) and a.GetIdx() not in hapto:
                a.SetNumExplicitHs(a.GetTotalNumHs())
            a.SetNoImplicit(True)
        mol.UpdatePropertyCache(strict=False)
        fix_special_carbons(mol)
        n_pi = fix_pi_ligands(mol, hapto)
        if n_pi:
            res["notes"].append(f"{n_pi} C-C bond(s) bound sideways to metal(s) read as pi-ligand")
            mol.UpdatePropertyCache(strict=False)
        gained = localise_charges(mol, hapto)
        for m, q in hapto_charge.items():
            gained[m] += q
        if flags["new_anions"]:             # anions created from radicals: balance on a metal
            first = next(k for k in gained)
            gained[first] += flags["new_anions"]
        if any(b.GetBeginAtomIdx() not in hapto and b.GetBondType() == Chem.BondType.SINGLE
               and b.GetBeginAtom().GetSymbol() == b.GetEndAtom().GetSymbol() == "C"
               and any({x.GetIdx() for x in b.GetBeginAtom().GetNeighbors() if is_metal(x)}
                       & {y.GetIdx() for y in b.GetEndAtom().GetNeighbors() if is_metal(y)})
               for b in mol.GetBonds()):
            res["problems"].append("eta2/eta3 pi-ligand is not handled: check this one")
        make_dative(mol)
        mol = sanitise(mol, gained)
        chelate = chelate and attach
        safe_sanitize(mol)
        if attach:
            close_cyclometalated(mol, res["notes"])
        if chelate:                     # 5/6-rings before solvent
            close_chelates(mol, res["notes"], small_bite=False)
            close_generic_chelates(mol, res["notes"])
        if attach:
            attach_free_ligands(mol, res["notes"])
        if chelate:                     # ligands just attached, then 4-rings
            Chem.FastFindRings(mol)
            close_chelates(mol, res["notes"], small_bite=False)
            close_generic_chelates(mol, res["notes"])
            close_chelates(mol, res["notes"], small_bite=True)
        finalise_metal_charges(mol, flags, res["notes"])
        safe_sanitize(mol)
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
        if sym in METALLOIDS and q == 0:       # covalent: no ionic oxidation state
            res["notes"][-1] = f"{sym}: covalent metalloid, {cn} bonds"
        usual = None if sym in METALLOIDS and q == 0 else OX.get(sym, (3,) if z in LANTHANIDES else None)
        if usual and q not in usual:
            hints = []
            for n in a.GetNeighbors():
                if n.GetFormalCharge() == -1 and n.GetSymbol() == "N":
                    hints.append("azolate N-" if n.GetIsAromatic() else "amido N-")
            hint = (f" - bound {', '.join(sorted(set(hints)))} donor(s): the input may be missing "
                    "an N-H hydrogen") if hints else ""
            res["problems"].append(
                f"unusual oxidation state {sym}({q:+d}); usual {usual}{hint}")
        lo, hi = cn_range(z)
        if cn and not lo <= cn <= hi:
            res["problems"].append(
                f"{sym} coordination number {cn} outside typical {lo}-{hi} "
                "(missing solvent, or bidentate/bridging ligands written as monodentate?)")
    total = Chem.GetFormalCharge(mol)
    if total:
        res["problems"].append(f"net charge {total:+d}: counter-ion missing?")

    out = Chem.MolToSmiles(mol)
    back = Chem.MolFromSmiles(out)
    if back is None:                    # hypervalent Ge cannot pass strict parsing
        back = Chem.MolFromSmiles(out, sanitize=False)
    if back is None:
        res["problems"].append("output SMILES does not re-parse")
        fatal = True
    res["mol"] = mol
    res["smiles"] = out
    res["status"] = "INVALID" if fatal else "CHECK" if res["problems"] else "VALID"
    return res


