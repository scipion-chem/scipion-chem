#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
RDKit helper used by ProtContactLigands.

Modes
-----
map:
    Map a selected 1-based heavy-atom index from a reference molecule onto
    a docked pose and write mapped_ligand_atom.json.

extract:
    Extract the coordinates of every heavy atom (excluding H and D) from
    one pose and write ligand_heavy_atoms.json.
"""

import argparse
import json
import os

from utils import parseMoleculeFile


MAPPED_OUTPUT = 'mapped_ligand_atom.json'
EXTRACTED_OUTPUT = 'ligand_heavy_atoms.json'


def loadMolecule(filename):
    """Load a molecule with the shared Scipion-chem parser."""

    molecule = parseMoleculeFile(filename)

    if molecule is None:
        raise ValueError(
            'Could not read molecule: {}'.format(filename)
        )

    if molecule.GetNumConformers() == 0:
        raise ValueError(
            'Molecule has no 3D coordinates: {}'.format(filename)
        )

    return molecule


def isHeavyAtom(atom):
    """Exclude hydrogen and deuterium, including isotope-labelled H."""

    symbol = atom.GetSymbol().upper()
    return symbol not in ('H', 'D') and atom.GetAtomicNum() > 1


def getHeavyAtomIndices(molecule):
    """Return RDKit indices of heavy atoms in original atom order."""

    return [
        atom.GetIdx()
        for atom in molecule.GetAtoms()
        if isHeavyAtom(atom)
    ]


def extractHeavyAtoms(pose):
    """Return coordinates, elements and indices for every heavy atom."""

    conformer = pose.GetConformer()
    atoms = []
    heavyAtomNumber = 0

    for atom in pose.GetAtoms():
        if not isHeavyAtom(atom):
            continue

        heavyAtomNumber += 1
        position = conformer.GetAtomPosition(atom.GetIdx())

        atoms.append({
            # 1-based original RDKit atom index (includes preceding H atoms).
            'atom_index': atom.GetIdx() + 1,
            # 1-based index among heavy atoms only.
            'heavy_atom_index': heavyAtomNumber,
            'element': atom.GetSymbol(),
            'coordinates': [
                float(position.x),
                float(position.y),
                float(position.z)
            ]
        })

    if not atoms:
        raise ValueError('The ligand contains no heavy atoms.')

    return atoms


def mapLigandAtom(reference, pose, atomIndex):
    """Map one reference heavy atom onto the docked pose."""

    referenceHeavy = getHeavyAtomIndices(reference)

    if not 1 <= atomIndex <= len(referenceHeavy):
        raise ValueError(
            'Heavy-atom index {} is outside the reference range (1-{}).'
            .format(atomIndex, len(referenceHeavy))
        )

    referenceIdx = referenceHeavy[atomIndex - 1]
    referenceAtom = reference.GetAtomWithIdx(referenceIdx)

    match = pose.GetSubstructMatch(reference)
    if not match:
        raise ValueError(
            'Could not map reference molecule onto pose.'
        )

    poseIdx = match[referenceIdx]
    poseAtom = pose.GetAtomWithIdx(poseIdx)

    if referenceAtom.GetAtomicNum() != poseAtom.GetAtomicNum():
        raise ValueError(
            'Mapped atom element mismatch: reference={}, pose={}'.format(
                referenceAtom.GetSymbol(), poseAtom.GetSymbol()
            )
        )

    position = pose.GetConformer().GetAtomPosition(poseIdx)

    return {
        'coordinates': [
            float(position.x),
            float(position.y),
            float(position.z)
        ],
        'element': poseAtom.GetSymbol(),
        'pose_atom_index': poseIdx + 1,
        'reference_atom_index': atomIndex
    }


def main():
    parser = argparse.ArgumentParser(
        description='RDKit atom mapping and heavy-atom coordinate extraction.'
    )
    parser.add_argument(
        '--mode', choices=('map', 'extract'), default='map',
        help='Operation to perform.'
    )
    parser.add_argument('--reference', required=False)
    parser.add_argument('--pose', required=True)
    parser.add_argument('--atom-index', type=int, required=False)
    args = parser.parse_args()

    pose = loadMolecule(args.pose)

    if args.mode == 'extract':
        result = {'atoms': extractHeavyAtoms(pose)}
        outputFile = os.path.join(os.getcwd(), EXTRACTED_OUTPUT)

    else:
        if not args.reference:
            parser.error('--reference is required in map mode.')
        if args.atom_index is None:
            parser.error('--atom-index is required in map mode.')

        reference = loadMolecule(args.reference)
        result = mapLigandAtom(
            reference, pose, args.atom_index
        )
        outputFile = os.path.join(os.getcwd(), MAPPED_OUTPUT)

    with open(outputFile, 'w') as handle:
        json.dump(result, handle)


if __name__ == '__main__':
    main()