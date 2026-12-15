"""Best-effort conversion of normalized E-SMILES to CXSMILES."""

from __future__ import annotations

import ast
import logging
import re

from rdkit import Chem

try:
    from . import chem_utils, markush
    from .translator import Patterns, Translator
except ImportError:  # Support running from package directory as working directory.
    import chem_utils
    import markush
    from translator import Patterns, Translator


logger = logging.getLogger(__name__)
_ATOM = re.compile(r"<(a|c|d)>(\d+):(.+?)</\1>")
_RING = re.compile(r"<r>(\d+(?:,\d+)*):(.+?)</r>")
_LOCAL = re.compile(rf"<g>((?:\[\d+:\d+\]:?)+)(?:\|Sg:({Patterns.repeat_count})\|)?</g>")
_AXIS = re.compile(r"<x>\[(\d+):(\d+)\]:(Ra|Sa)</x>")


def _escape(text: str) -> str:
    # RDKit writes labels and data verbatim. Escape CX delimiters exactly once.
    return re.sub(r"[&;$|{},:\s]", lambda m: f"&#{ord(m[0])};", text)


def _data(mol, atoms, name, value):
    """Store unresolved semantics as indexed data, without inventing bonds."""
    group = Chem.CreateMolDataSubstanceGroup(mol, "esmi_" + name, _escape(value))
    group.SetAtoms(sorted(atoms))


def _sru(mol, atoms, count):
    group = Chem.CreateMolSubstanceGroup(mol, "SRU")
    group.SetAtoms(sorted(atoms))
    group.SetProp("LABEL", _escape(count))
    group.SetProp("CONNECT", "HT")


def _apply_repeats(mol, groups, ext, ports):
    if ext:
        count = Translator.parse_extension(ext)[3:]
        atoms = set(range(mol.GetNumAtoms()))
        # Legacy whole repeats may omit both <d> records.
        if not ports and not groups:
            ports = {a.GetIdx() for a in mol.GetAtoms() if not a.GetAtomicNum() and a.GetDegree() == 1}
        if (len(ports) == 2 and len(atoms) > 2 and len(Chem.GetMolFrags(mol)) == 1
                and all(chem_utils.is_single_bond(mol.GetAtomWithIdx(i).GetBonds()[0]) for i in ports)):
            _sru(mol, atoms - ports, count)
        else:
            _data(mol, atoms, "whole", count)

    for pairs, count in _LOCAL.findall(groups):
        edges = [(int(i), int(j)) for i, j in re.findall(r"\[(\d+):(\d+)\]", pairs)]
        cuts = {frozenset(pair) for pair in edges}
        if len(cuts) != len(edges) or any(
            i == j or max(i, j) >= mol.GetNumAtoms() or not mol.GetBondBetweenAtoms(i, j)
            for i, j in edges
        ):
            continue
        inside = markush._component_without_edges(mol, edges[0][0], cuts)
        if any(i not in inside or j in inside for i, j in edges):
            continue
        if (len(edges) == 2 and edges[0][1] != edges[1][1]
                and all(chem_utils.is_single_bond(mol.GetBondBetweenAtoms(i, j)) for i, j in edges)):
            _sru(mol, inside, count or "n")
        else:
            # A pendant repeat attaches all copies to the same core.
            _data(mol, inside, "pendant" if len(edges) == 1 else "repeat", count or "n")


def _apply_atom_labels(mol, groups):
    ports = set()
    links = []
    for tag, index, label in _ATOM.findall(groups):
        idx = int(index)
        if idx >= mol.GetNumAtoms():
            continue
        atom = mol.GetAtomWithIdx(idx)
        if atom.HasProp("atomLabel"):
            _data(mol, [idx], tag, label)
            continue
        if label == "<dum>" and atom.GetAtomicNum() == 0 and atom.GetDegree() == 1:
            ports.add(idx)
            label = f"_AP{len(ports)}"
        elif tag == "c":
            label = "c" + label
        elif tag == "a" and label.startswith("CH"):
            repeat = re.fullmatch(rf"CH(?:2|\[2\])\?({Patterns.repeat_count})", label)
            if repeat and atom.GetDegree() == 2 and markush._is_safe_carbon_chain_repeat_target(atom):
                count = repeat[1]
                bounds = re.fullmatch(r"([1-9]\d*)-([1-9]\d*)", count)
                if bounds and int(bounds[1]) < int(bounds[2]) <= 1024:
                    left, right = (a.GetIdx() + 1 for a in atom.GetNeighbors())
                    links.append(f"{bounds[1]} {bounds[2]} 2 {idx+1} {left} {idx+1} {right}")
                elif re.fullmatch(Patterns.repeat_symbol, count):
                    _sru(mol, [idx], count)
                else:
                    atom.SetProp("atomLabel", _escape(label))
                    continue
                chem_utils.alter_atom(atom, smiles="C")
                atom.UpdatePropertyCache()
                continue
        atom.SetProp("atomLabel", _escape(label))
    if links:
        mol.SetProp("_molLinkNodes", "|".join(links))
    return ports


def _apply_annotations(mol, groups):
    for nested in re.findall(r"<s>(.*?)</s>", groups, re.DOTALL):
        _data(mol, range(mol.GetNumAtoms()), "substructure", nested)
    groups = re.sub(r"<s>.*?</s>", "", groups, flags=re.DOTALL)
    for arc, name, start, end in re.findall(r"<v>(\d+):([^:<]*):\[(\d+):(\d+)\]</v>", groups):
        pair = [int(start), int(end)]
        if pair[0] != pair[1] and max(pair) < mol.GetNumAtoms():
            _data(mol, pair, "v" + arc, name)
            for label in re.findall(rf"<r><v>{arc}:(.+?)</r>", groups):
                _data(mol, pair, "v" + arc + "_label", label)
    for index, label in re.findall(r"<r><c>(\d+):(.+?)</r>", groups):
        if int(index) < mol.GetNumAtoms():
            _data(mol, [int(index)], "circle_label", label)
    return groups


def _add_ring_attachments(mol, groups):
    """m: references the disposable end of a disconnected substituent."""
    rings = mol.GetRingInfo().AtomRings()
    attachments = []
    output = Chem.RWMol(mol)
    for indices, label in _RING.findall(groups):
        ids = {int(i) for i in indices.split(",")}
        if max(ids) >= len(rings):
            continue
        atoms = {i for ring in ids for i in rings[ring]}
        targets = sorted(i for i in atoms if mol.GetAtomWithIdx(i).GetNumImplicitHs() > 0)
        if "?" in label or not targets or any(not mol.GetAtomWithIdx(i).GetAtomicNum() for i in atoms):
            _data(output, atoms, "ring", label)
            continue
        smiles = chem_utils.get_abbrev_smi().get(label)
        fragment = None
        if smiles and "*" not in smiles and "." not in smiles:
            fragment = chem_utils.parse_smiles("*" + smiles)
        if fragment is None:
            fragment = chem_utils.parse_smiles("**")
            fragment.GetAtomWithIdx(1).SetProp("atomLabel", _escape(label))
        attachments.append((output.GetNumAtoms(), targets))
        output.InsertMol(fragment)
    return output, attachments


def _write(mol, attachments=()):
    params = Chem.SmilesWriteParams()
    params.canonical = not attachments
    # RDKit can assign seven radical electrons to dative [Na+] and
    # emit a bare index or merge it into an unrelated radical field.
    cx = Chem.MolToCXSmiles(mol, params)
    if "C:" in cx and any(a.GetNumRadicalElectrons() > 3 for a in mol.GetAtoms()):
        for atom in mol.GetAtoms():
            if atom.GetNumRadicalElectrons() > 3:
                atom.SetNumRadicalElectrons(0)
        cx = Chem.MolToCXSmiles(mol, params)
    if not attachments:
        return cx
    # RDKit reads m: but its CX writer omits it. Use its SMILES traversal.
    Chem.MolToSmiles(mol, params)
    order = ast.literal_eval(mol.GetProp("_smilesAtomOutputOrder"))
    output = {atom: idx for idx, atom in enumerate(order)}
    field = "m:" + ",".join(
        f"{output[dummy]}:" + ".".join(str(output[i]) for i in targets)
        for dummy, targets in attachments
    )
    return f"{cx[:-1]},{field}|" if cx.endswith("|") else f"{cx} |{field}|"


def _axis_cx(mol, i, j, state):
    """RDKit's CW/CCW depends on ligand order. Check the CIP assignment twice."""
    bond = mol.GetBondBetweenAtoms(i, j)
    if not bond or bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE:
        return None
    if any(mol.GetAtomWithIdx(idx).GetHybridization() != Chem.HybridizationType.SP2 for idx in (i, j)):
        return None
    expected = {"Ra": "M", "Sa": "P"}[state]

    def matches(graph, axis):
        Chem.AssignCIPLabels(graph, [], [axis.GetIdx()], 10000)
        return axis.HasProp("_CIPCode") and axis.GetProp("_CIPCode") == expected

    for stereo in (Chem.BondStereo.STEREOATROPCW, Chem.BondStereo.STEREOATROPCCW):
        trial = Chem.Mol(mol)
        axis = trial.GetBondWithIdx(bond.GetIdx())
        axis.SetStereo(stereo)
        if not matches(trial, axis):
            continue
        cx = _write(trial)
        Chem.MolToSmiles(trial)
        order = ast.literal_eval(trial.GetProp("_smilesAtomOutputOrder"))
        check = chem_utils.parse_smiles(cx)
        if check:
            restored = check.GetBondBetweenAtoms(order.index(i), order.index(j))
            if restored and matches(check, restored):
                return cx
    return None


def _convert_refactored_esmi_to_cxsmiles(esmi: str, *, error_msg: bool = False) -> str:
    """Export the normalized graph once. Keep its SMILES if CX writing fails."""
    smi, _, trailing = esmi.partition("<sep>")
    try:
        mol = chem_utils.parse_smiles(smi)
        if not mol or not mol.GetNumAtoms():
            return smi
        if not trailing:
            return _write(mol)
        groups, ext = Translator.parse_trailing(trailing)
        if any(tag in groups for tag in ("<s>", "<v>", "<r><c>")):
            groups = _apply_annotations(mol, groups)
        ports = _apply_atom_labels(mol, groups)
        if ext or "<g>" in groups:
            _apply_repeats(mol, groups, ext, ports)
        if any(marker in smi for marker in ("@", "/", "\\")):
            try:
                markush._restore_compact_stereo(mol, smi)
            except markush._UnexpandableRepeat:
                pass
        for left, right, state in _AXIS.findall(groups):
            i, j = int(left), int(right)
            if not i < j < mol.GetNumAtoms():
                continue
            if _AXIS.fullmatch(groups) and not ext and "*" not in smi:
                try:
                    cx = _axis_cx(mol, i, j, state)
                    if cx:
                        return cx
                except (AttributeError, RuntimeError, ValueError):
                    pass
            _data(mol, [i, j], "axis", state)
        if "<r>" in groups:
            annotated, attachments = _add_ring_attachments(mol, groups)
            return _write(annotated, attachments)
        return _write(mol)
    except Exception as exc:
        if error_msg:
            logger.warning("Could not export CXSMILES annotations: %s", exc)
        return smi
