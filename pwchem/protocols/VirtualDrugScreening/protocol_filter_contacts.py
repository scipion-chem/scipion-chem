# -*- coding: utf-8 -*-
# **************************************************************************
# *
# * Authors:   Blanca Pueche (blanca.pueche@cnb.csic.es)
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************

"""
This module will extract the ligand from a complex pdb.
"""

import os
import json
import csv
import numpy as np

from pyworkflow.protocol import params
from pwem.protocols import EMProtocol

from pwchem.objects import SetOfSmallMolecules
from pwchem.utils import pdbqt2other, getBaseName, parseAtomStruct, \
    calculateDistance, convertToSdf, getChainIds
from pwchem import Plugin as pwchemPlugin
from pwchem.constants import RDKIT_DIC

SPECIFIC_ATOM_MODE = 0
ANY_ATOM_MODE = 1


class ProtContactLigands(EMProtocol):
    """
            Filters docked small molecules based on the distance between a selected
            ligand atom and a selected receptor atom.

            The protocol evaluates a specific atom-to-atom contact for each docked
            ligand in an input SetOfSmallMolecules. The ligand atom is identified
            by its 1-based position among the heavy atoms of a reference ligand.
            RDKit is used to map this atom onto the corresponding atom in each
            docked pose, allowing the protocol to retrieve its coordinates even
            when the atom ordering differs between the reference molecule and the
            docked structures.

            Molecules are retained when the distance between the mapped ligand atom
            and the selected receptor atom is equal to or below the specified
            cutoff. The evaluation results are also recorded in a CSV report.

            Workflow
            --------
            1. Receive a SetOfSmallMolecules containing docked ligand poses and
               their associated receptor structure.
            2. Retrieve the receptor structure and validate the filtering
               parameters.
            3. Select the first ligand pose as the reference for ligand atom
               mapping.
            4. Load the receptor structure, converting it from PDBQT to PDB when
               necessary.
            5. Identify the selected receptor chain and residue.
            6. Retrieve the coordinates of the selected receptor atom.
            7. Iterate over the input docked ligands.
            8. Convert the reference ligand and each docked pose to SDF format
               when necessary.
            9. Use RDKit to map the selected reference ligand heavy atom onto the
               corresponding atom in each docked pose.
            10. Retrieve the mapped ligand atom coordinates and calculate the
                Euclidean distance to the selected receptor atom.
            11. Retain ligands whose atom-to-atom distance is equal to or below
                the specified cutoff.
            12. Write the evaluation results for all ligands to a CSV report.
            13. Create an output SetOfSmallMolecules containing the retained
                docked ligands.

            Input
            -----
            - inputLigandSet:
                SetOfSmallMolecules containing the docked ligand poses to
                evaluate.

                The input set must be marked as docked and must contain an
                accessible receptor structure associated with the docking results.

            Parameters
            ----------
            - Receptor chain:
                Chain identifier of the receptor containing the residue to
                evaluate.

                The chain is selected using the chain-selection wizard.

            - Receptor residue:
                Residue in the selected receptor chain containing the atom to
                evaluate.

                The residue is selected using the residue-selection wizard. Its
                residue index and, when available, residue name are used to
                identify it in the receptor structure.

            - Receptor atom:
                Name of the receptor atom whose coordinates will be used for
                contact evaluation.

                The atom name must correspond to the name displayed in PyMOL,
                such as ``OG``, ``CA`` or ``OD1``. It must be an actual atom name,
                not a sequential atom label.

            - Ligand atom:
                1-based index of the selected ligand heavy atom in the reference
                ligand.

                Hydrogen and deuterium atoms are excluded from the indexing.
                The selected atom is mapped onto the corresponding atom in each
                docked pose using RDKit.

                The default value is 0, but a valid index starting from 1 must be
                provided.

            - Distance cutoff:
                Maximum allowed distance, in Å, between the selected ligand atom
                and the selected receptor atom.

                A ligand is retained when its calculated distance is equal to or
                below this cutoff.

                The default value is 4 Å.

            Atom Mapping and Distance Evaluation
            ------------------------------------
            The protocol uses the first molecule in the input set as the reference
            for identifying the selected ligand atom.

            Before mapping, the reference ligand and each docked pose are converted
            to SDF format using the available molecular conversion utilities.

            The RDKit atom-mapping script identifies the atom corresponding to the
            selected reference heavy-atom index in each docked pose and returns:

            - The mapped atom coordinates.
            - The mapped atom element.
            - The mapped atom index in the pose.

            The protocol then calculates the Euclidean distance between the mapped
            ligand atom and the selected receptor atom.

            The filtering criterion is:

            - Retained: distance <= cutoff.
            - Discarded: distance > cutoff.

            Molecules that cannot be evaluated, for example because atom mapping
            fails or the required pose file is unavailable, are discarded and
            reported with the corresponding error in the CSV file.

            Output
            ------
            - outputSmallMolecules:
                SetOfSmallMolecules containing the docked ligands that satisfy the
                specified atom-to-atom distance criterion.

                The output set preserves the input set information and associated
                receptor structure. It is marked as docked, and each retained
                molecule is copied from the input set.

            - contact_distances.csv:
                CSV report containing the evaluation results for every input
                molecule, including:

                - Molecule name
                - Docked pose file
                - Reference ligand file
                - Receptor chain
                - Receptor residue
                - Receptor atom
                - Reference ligand heavy-atom index
                - Mapped atom index in the docked pose
                - Mapped ligand atom element
                - Ligand atom coordinates
                - Receptor atom coordinates
                - Calculated distance
                - Distance cutoff
                - Retention status
                - Error message, when applicable

            Summary
            -------
            The protocol filters docked ligands according to a selected
            ligand–receptor atom contact.

            The output contains only the molecules whose mapped ligand atom is
            within the specified distance cutoff of the selected receptor atom.
            Detailed evaluation results are available in
            ``contact_distances.csv``.

            Use Cases
            ---------
            - Filtering docked ligands based on a specific protein–ligand contact
            - Identifying poses that preserve interactions with selected
              active-site residues
            - Prioritizing docking poses according to a known interaction
              constraint
            - Selecting ligands that position a specific functional group near a
              target receptor atom
            - Applying atom-level geometric constraints to docking results
            - Preparing filtered ligand collections for downstream analysis

            Notes
            -----
            The input must be a docked SetOfSmallMolecules with an accessible
            associated receptor structure.

            The first molecule in the input set is used as the reference ligand
            for atom mapping. The selected ligand atom index therefore refers to
            this reference molecule and must identify the same chemical atom in
            the other docked poses.

            Atom mapping is performed using RDKit and does not rely on the
            sequential atom ordering being identical between the reference ligand
            and the docked poses.

            The ligand atom index is 1-based and excludes hydrogen and deuterium
            atoms. The receptor atom is identified by its atom name within the
            selected residue.

            The selected receptor atom must be a unique heavy atom in the selected
            residue. Hydrogen and deuterium atoms cannot be used for the distance
            evaluation.

            The protocol evaluates one ligand atom against one receptor atom.
            It does not calculate the minimum distance between the complete
            ligand and receptor, nor does it evaluate all possible interactions
            between the two molecules.

            The distance cutoff must be positive. A ligand is retained when its
            calculated distance is exactly equal to the cutoff as well as when it
            is shorter.

            Individual ligand evaluation errors do not stop the entire filtering
            procedure. Molecules that cannot be evaluated are discarded, and
            their errors are recorded in the CSV report.
            """

    _label = 'Filter contact ligands'

    def _defineParams(self, form):
        form.addSection(label='Input')

        form.addParam(
            'inputLigandSet', params.PointerParam,
            label='Input docked ligands: ',
            allowsNull=False, important=True,
            pointerClass='SetOfSmallMolecules',
            help='Set of docked ligands to filter.'
        )

        form.addParam(
            'contactMode', params.EnumParam,
            label='Contact mode: ',
            choices=[
                'Specific ligand atom - specific receptor atom',
                'Any ligand heavy atom - any atom in receptor residue'
            ],
            default=SPECIFIC_ATOM_MODE,
            display=params.EnumParam.DISPLAY_HLIST,
            help=(
                'Choose whether to evaluate one mapped ligand atom against '
                'one named receptor atom, or the minimum distance between '
                'all ligand heavy atoms and all heavy atoms in the selected '
                'receptor residue.'
            )
        )

        form.addParam(
            'recChain', params.StringParam,
            label='Receptor chain: ', default='',
            help='Chain containing the receptor residue to evaluate.'
        )
        form.addParam(
            'recResidue', params.StringParam,
            label='Receptor residue: ', default='',
            help='Select the receptor residue using the residue wizard.'
        )

        form.addParam(
            'recAtom', params.StringParam,
            label='Receptor atom: ', default='',
            condition='contactMode==0',
            help=(
                'Atom name in the selected residue, as displayed in PyMOL '
                '(for example OG, CA or OD1). Only used in specific atom mode.'
            )
        )
        form.addParam(
            'ligAtom', params.IntParam,
            label='Ligand atom: ', default=0,
            condition='contactMode==0',
            help=(
                '1-based index among the heavy atoms of the first ligand pose. '
                'Hydrogen and deuterium are excluded.'
            )
        )

        form.addParam(
            'cutoff', params.FloatParam,
            label='Distance cutoff (A): ', default=4.0,
            help='Maximum allowed distance in angstroms (inclusive).'
        )

    # ------------------------------------------------------------------
    # Protocol steps
    # ------------------------------------------------------------------

    def _insertAllSteps(self):
        self._insertFunctionStep(self.filterLigandsStep)
        self._insertFunctionStep(self.createOutputStep)

    def filterLigandsStep(self):
        """Evaluate every ligand and write the contact report."""

        (
            inputSet,
            referenceFile,
            cutoff,
            ligandAtomIndex
        ) = self._prepareFilteringInputs()

        receptorData = self._prepareReceptorCoordinates(inputSet)

        self._passingMolecules = []
        reportFile = self._getPath('contact_distances.csv')

        with open(reportFile, 'w', newline='') as csvfile:
            writer = csv.writer(csvfile)
            self._writeReportHeader(writer)

            for molecule in inputSet:
                result = self._evaluateMolecule(
                    molecule=molecule,
                    referenceFile=referenceFile,
                    receptorData=receptorData,
                    cutoff=cutoff,
                    ligandAtomIndex=ligandAtomIndex
                )
                self._writeMoleculeResult(
                    writer=writer,
                    molecule=molecule,
                    result=result,
                    referenceFile=referenceFile,
                    receptorData=receptorData,
                    cutoff=cutoff,
                    ligandAtomIndex=ligandAtomIndex
                )

        self.info(
            'Contact filtering completed. Results saved to {}.'.format(
                reportFile
            )
        )

    def createOutputStep(self):
        """Create the output set containing the retained molecules."""

        inputSet = self.inputLigandSet.get()
        outputSet = SetOfSmallMolecules().create(
            outputPath=self._getPath()
        )

        outputSet.copyInfo(inputSet)
        outputSet.setProteinFile(inputSet.getProteinFile())
        outputSet.setDocked(True)

        for molecule in self._passingMolecules:
            outputSet.append(molecule)

        self._defineOutputs(outputSmallMolecules=outputSet)
        self._defineSourceRelation(self.inputLigandSet, outputSet)

        self.info(
            'Contact filtering completed: {} molecules retained out of {}.'
            .format(len(self._passingMolecules), inputSet.getSize())
        )

    # ------------------------------------------------------------------
    # Validation and protocol information
    # ------------------------------------------------------------------

    def _validate(self):
        validations = []

        if not self.inputLigandSet.get():
            return ['Please provide an input set of docked ligands.']

        molSet = self.inputLigandSet.get()

        if not molSet.isDocked():
            validations.append(
                '{} is not docked yet.'.format(molSet)
            )

        if molSet.getSize() == 0:
            validations.append('The input ligand set is empty.')

        if self.cutoff.get() <= 0:
            validations.append('Distance cutoff must be positive.')

        if not self.recChain.get().strip():
            validations.append('Please specify a receptor chain.')

        if not self.recResidue.get().strip():
            validations.append('Please select a receptor residue.')

        if self.contactMode.get() == SPECIFIC_ATOM_MODE:
            if self.ligAtom.get() < 1:
                validations.append(
                    'Ligand heavy-atom index must be greater than or equal to 1.'
                )

            if not self.recAtom.get().strip():
                validations.append(
                    'Please specify a receptor atom name.'
                )

        return validations

    def _summary(self):
        return []

    def _methods(self):
        return []

    def _warnings(self):
        return []

    # ------------------------------------------------------------------
    # Input and receptor preparation
    # ------------------------------------------------------------------

    def _prepareFilteringInputs(self):
        """Check the input set and obtain the reference ligand if needed."""

        inputSet = self.inputLigandSet.get()
        receptorFile = inputSet.getProteinFile()

        if not receptorFile or not os.path.isfile(receptorFile):
            raise ValueError(
                'The input ligand set has no accessible receptor file.'
            )

        cutoff = float(self.cutoff.get())
        if cutoff <= 0:
            raise ValueError('Distance cutoff must be positive.')

        if inputSet.getSize() == 0:
            raise ValueError('The input ligand set is empty.')

        if self.contactMode.get() == SPECIFIC_ATOM_MODE:
            ligandAtomIndex = int(self.ligAtom.get())
            if ligandAtomIndex < 1:
                raise ValueError('Ligand atom index must be >= 1.')

            referenceFile = self._getPoseFile(next(iter(inputSet)))
            self.info(
                'Reference ligand for atom mapping: {}'.format(referenceFile)
            )
        else:
            ligandAtomIndex = None
            referenceFile = None

        return inputSet, referenceFile, cutoff, ligandAtomIndex

    def _prepareReceptorCoordinates(self, inputSet):
        """Load the receptor and return coordinates for the selected residue."""

        receptorFile = self.convertFormat(inputSet.getProteinFile())
        receptor = parseAtomStruct(receptorFile)
        targetResidue = self._getReceptorResidue(receptor)

        if self.contactMode.get() == SPECIFIC_ATOM_MODE:
            coordinates = self._getReceptorAtomCoordinates(targetResidue)
            return {
                'mode': SPECIFIC_ATOM_MODE,
                'coordinates': coordinates
            }

        atoms = self._getReceptorHeavyAtomCoordinates(targetResidue)
        if not atoms:
            raise ValueError(
                'The selected receptor residue contains no heavy atoms.'
            )

        return {
            'mode': ANY_ATOM_MODE,
            'atoms': atoms,
            'coordinates': np.asarray(
                [atom['coordinates'] for atom in atoms],
                dtype=float
            )
        }

    def _getReceptorResidue(self, structure):
        """Find the selected receptor residue using the wizard outputs."""

        try:
            chainIds = getChainIds(self.recChain.get())
            if not chainIds:
                raise ValueError('No chain identifier was selected.')
            chainId = chainIds[0]

            residueData = json.loads(self.recResidue.get())
            residueIndex = str(residueData['index']).split('-')[0]
            residueName = residueData.get('residue', '')

        except (TypeError, ValueError, KeyError, IndexError) as exc:
            raise ValueError(
                'Could not interpret the selected receptor chain or residue. '
                'Check the wizard selections. {}'.format(exc)
            )

        matches = []

        for model in structure:
            if chainId not in model:
                continue

            chain = model[chainId]
            for residue in chain:
                heteroFlag, resseq, _ = residue.id

                if (
                        str(resseq) == residueIndex
                        and heteroFlag == ' '
                        and (
                        not residueName
                        or residue.resname == residueName
                )
                ):
                    matches.append(residue)

        if not matches:
            raise ValueError(
                'Residue {} in chain {} was not found in the receptor.'
                .format(residueIndex, chainId)
            )

        if len(matches) > 1:
            self.warning(
                'More than one matching residue was found; using the first.'
            )

        return matches[0]

    def _getReceptorAtomCoordinates(self, residue):
        """Return coordinates of the named heavy atom in the residue."""

        atomName = self.recAtom.get().strip()
        if not atomName:
            raise ValueError('Please specify a receptor atom name.')

        matches = [
            atom for atom in residue.get_atoms()
            if atom.get_name().strip() == atomName
        ]

        if len(matches) != 1:
            availableAtoms = [
                atom.get_name().strip()
                for atom in residue.get_atoms()
            ]
            raise ValueError(
                'Expected exactly one atom named "{}" in residue {}, '
                'but found {}. Available atoms: {}'.format(
                    atomName, residue.resname, len(matches),
                    ', '.join(availableAtoms)
                )
            )

        atom = matches[0]
        element = (atom.element or '').strip().upper()

        if element in ('H', 'D'):
            raise ValueError(
                'Selected receptor atom "{}" is hydrogen or deuterium.'
                .format(atomName)
            )

        return np.asarray(atom.coord, dtype=float)

    @staticmethod
    def _isHeavyReceptorAtom(atom):
        """Return True for atoms other than hydrogen or deuterium."""

        element = (atom.element or '').strip().upper()
        if element:
            return element not in ('H', 'D')

        # Fallback for structures where the element field is not populated.
        atomName = atom.get_name().strip().upper()
        return not atomName.startswith(('H', 'D'))

    def _getReceptorHeavyAtomCoordinates(self, residue):
        """Return all heavy-atom names, elements and coordinates in a residue."""

        atoms = []
        for atom in residue.get_atoms():
            if not self._isHeavyReceptorAtom(atom):
                continue

            atoms.append({
                'name': atom.get_name().strip(),
                'element': (atom.element or '').strip().upper(),
                'coordinates': np.asarray(atom.coord, dtype=float)
            })

        return atoms

    # ------------------------------------------------------------------
    # Per-ligand evaluation
    # ------------------------------------------------------------------

    def _evaluateMolecule(
            self,
            molecule,
            referenceFile,
            receptorData,
            cutoff,
            ligandAtomIndex
    ):
        """Evaluate one ligand according to the selected contact mode."""

        result = {
            'poseFile': '',
            'ligandCoordinates': None,
            'ligandElement': '',
            'poseAtomIndex': '',
            'receptorAtomName': '',
            'receptorElement': '',
            'receptorCoordinates': None,
            'distance': None,
            'error': '',
            'keep': False
        }

        try:
            poseFile = self._getPoseFile(molecule)
            result['poseFile'] = poseFile

            if self.contactMode.get() == SPECIFIC_ATOM_MODE:
                self._evaluateSpecificAtom(
                    result, referenceFile, poseFile,
                    receptorData, cutoff, ligandAtomIndex
                )
            else:
                self._evaluateAnyAtom(
                    result, poseFile, receptorData, cutoff
                )

            if result['keep']:
                self._passingMolecules.append(molecule.clone())

            self._logMoleculeEvaluation(result, ligandAtomIndex)

        except Exception as exc:
            result['error'] = str(exc)
            result['keep'] = False
            self.warning(
                'Could not evaluate {}: {}'.format(
                    molecule.getMolName(), result['error']
                )
            )

        return result

    def _evaluateSpecificAtom(
            self, result, referenceFile, poseFile,
            receptorData, cutoff, ligandAtomIndex
    ):
        """Evaluate the selected mapped ligand atom against one receptor atom."""

        (
            result['ligandCoordinates'],
            result['ligandElement'],
            result['poseAtomIndex']
        ) = self._getMappedLigandAtomCoordinates(referenceFile, poseFile)

        result['receptorCoordinates'] = receptorData['coordinates']
        result['receptorAtomName'] = self.recAtom.get().strip()

        result['distance'] = calculateDistance(
            result['ligandCoordinates'],
            result['receptorCoordinates']
        )
        result['keep'] = result['distance'] <= cutoff

    def _evaluateAnyAtom(self, result, poseFile, receptorData, cutoff):
        """Evaluate the minimum heavy-atom distance to the selected residue."""

        ligandAtoms = self._getLigandHeavyAtomCoordinates(poseFile)
        receptorAtoms = receptorData['atoms']

        if not ligandAtoms:
            raise ValueError('The ligand contains no heavy atoms.')

        ligandCoordinates = np.asarray(
            [atom['coordinates'] for atom in ligandAtoms],
            dtype=float
        )
        receptorCoordinates = receptorData['coordinates']

        # Shape: (number of ligand atoms, number of receptor residue atoms).
        delta = (
                ligandCoordinates[:, np.newaxis, :]
                - receptorCoordinates[np.newaxis, :, :]
        )
        distances = np.linalg.norm(delta, axis=2)

        ligandIndex, receptorIndex = np.unravel_index(
            np.argmin(distances), distances.shape
        )

        closestLigandAtom = ligandAtoms[ligandIndex]
        closestReceptorAtom = receptorAtoms[receptorIndex]

        result['ligandCoordinates'] = closestLigandAtom['coordinates']
        result['ligandElement'] = closestLigandAtom['element']
        result['poseAtomIndex'] = closestLigandAtom['atom_index']
        result['receptorCoordinates'] = closestReceptorAtom['coordinates']
        result['receptorAtomName'] = closestReceptorAtom['name']
        result['receptorElement'] = closestReceptorAtom['element']
        result['distance'] = float(distances[ligandIndex, receptorIndex])
        result['keep'] = result['distance'] <= cutoff

    def _logMoleculeEvaluation(self, result, ligandAtomIndex):
        """Print the result of one ligand evaluation."""

        mode = self.contactMode.get()
        ligandLabel = (
            'reference heavy atom {}'.format(ligandAtomIndex)
            if mode == SPECIFIC_ATOM_MODE
            else 'closest ligand atom {}'.format(result['poseAtomIndex'])
        )

        print(
            '{} | {} ({}) at {} | receptor atom {} ({}) at {} | '
            'distance={:.3f} A | retained={}'.format(
                os.path.basename(result['poseFile']),
                ligandLabel,
                result['ligandElement'],
                np.round(result['ligandCoordinates'], 3).tolist(),
                result['receptorAtomName'],
                result['receptorElement'],
                np.round(result['receptorCoordinates'], 3).tolist(),
                result['distance'],
                result['keep']
            )
        )

    # ------------------------------------------------------------------
    # CSV report
    # ------------------------------------------------------------------

    def _writeReportHeader(self, writer):
        writer.writerow([
            'Molecule',
            'Contact mode',
            'Pose file',
            'Reference ligand file',
            'Receptor chain',
            'Receptor residue',
            'Receptor atom',
            'Reference ligand heavy-atom index',
            'Ligand pose atom index (1-based RDKit index)',
            'Ligand element',
            'Ligand atom coordinates (A)',
            'Receptor atom element',
            'Receptor atom coordinates (A)',
            'Distance (A)',
            'Cutoff (A)',
            'Retained',
            'Error'
        ])

    def _writeMoleculeResult(
            self, writer, molecule, result, referenceFile,
            receptorData, cutoff, ligandAtomIndex
    ):
        modeLabel = (
            'specific atom-atom'
            if self.contactMode.get() == SPECIFIC_ATOM_MODE
            else 'any ligand heavy atom-any residue heavy atom'
        )

        ligandCoordinates = result['ligandCoordinates']
        receptorCoordinates = result['receptorCoordinates']
        distance = result['distance']

        writer.writerow([
            molecule.getMolName(),
            modeLabel,
            result['poseFile'],
            referenceFile or '',
            self.recChain.get(),
            self.recResidue.get(),
            result['receptorAtomName'],
            ligandAtomIndex if ligandAtomIndex is not None else '',
            result['poseAtomIndex'],
            result['ligandElement'],
            (
                np.round(ligandCoordinates, 3).tolist()
                if ligandCoordinates is not None else ''
            ),
            result['receptorElement'],
            (
                np.round(receptorCoordinates, 3).tolist()
                if receptorCoordinates is not None else ''
            ),
            '{:.3f}'.format(distance) if distance is not None else '',
            cutoff,
            'Yes' if result['keep'] else 'No',
            result['error']
        ])

    # ------------------------------------------------------------------
    # Molecular file handling and RDKit script calls
    # ------------------------------------------------------------------

    @staticmethod
    def _getPoseFile(molecule):
        """Obtain the pose file associated with a SmallMolecule."""

        poseFile = molecule.getPoseFile()
        if poseFile and os.path.isfile(poseFile):
            return poseFile

        molFile = molecule.getFileName()
        if molFile and os.path.isfile(molFile):
            return molFile

        raise ValueError(
            'Could not locate a valid pose file for molecule {}.'
            .format(molecule.getMolName())
        )

    def convertFormat(self, filename):
        """Convert PDBQT receptor files to PDB; read other formats directly."""

        if filename.lower().endswith('.pdbqt'):
            outFile = os.path.abspath(
                self._getExtraPath(getBaseName(filename) + '.pdb')
            )
            return pdbqt2other(self, filename, outFile)

        return filename

    def _getMappedLigandAtomCoordinates(self, referenceFile, poseFile):
        """Run the RDKit helper in map mode."""

        referenceFile = convertToSdf(self, referenceFile)
        poseFile = convertToSdf(self, poseFile)

        outputDirectory = os.path.abspath(self._getTmpPath())
        os.makedirs(outputDirectory, exist_ok=True)
        outputFile = os.path.join(
            outputDirectory, 'mapped_ligand_atom.json'
        )

        if os.path.isfile(outputFile):
            os.remove(outputFile)

        args = (
            '--mode map '
            '--reference "{}" '
            '--pose "{}" '
            '--atom-index {}'
        ).format(
            os.path.abspath(referenceFile),
            os.path.abspath(poseFile),
            int(self.ligAtom.get())
        )

        pwchemPlugin.runScript(
            self,
            'rdkit_map_ligand_atom.py',
            args,
            env=RDKIT_DIC,
            popen=True,
            cwd=outputDirectory
        )

        if not os.path.isfile(outputFile):
            raise RuntimeError(
                'RDKit mapping script did not produce: {}'.format(outputFile)
            )

        with open(outputFile, 'r') as handle:
            data = json.load(handle)

        return (
            np.asarray(data['coordinates'], dtype=float),
            data['element'],
            data['pose_atom_index']
        )

    def _getLigandHeavyAtomCoordinates(self, poseFile):
        """Run the RDKit helper in extract mode and return all heavy atoms."""

        poseFile = convertToSdf(self, poseFile)

        outputDirectory = os.path.abspath(self._getTmpPath())
        os.makedirs(outputDirectory, exist_ok=True)
        outputFile = os.path.join(
            outputDirectory, 'ligand_heavy_atoms.json'
        )

        if os.path.isfile(outputFile):
            os.remove(outputFile)

        args = '--mode extract --pose "{}"'.format(
            os.path.abspath(poseFile)
        )

        pwchemPlugin.runScript(
            self,
            'rdkit_map_ligand_atom.py',
            args,
            env=RDKIT_DIC,
            popen=True,
            cwd=outputDirectory
        )

        if not os.path.isfile(outputFile):
            raise RuntimeError(
                'RDKit extraction script did not produce: {}'.format(
                    outputFile
                )
            )

        with open(outputFile, 'r') as handle:
            data = json.load(handle)

        return data['atoms']

