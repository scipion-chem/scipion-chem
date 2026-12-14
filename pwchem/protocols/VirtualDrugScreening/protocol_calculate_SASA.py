# -*- coding: utf-8 -*-
# **************************************************************************
# *
# * Authors: Daniel Del Hoyo (ddelhoyo@cnb.csic.es)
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
# *  e-mail address 'you@yourinstitution.email'
# *
# **************************************************************************


"""
This protocol is used to calculate the SASA of an AtomStruct

"""
import os, json
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from pyworkflow.object import Float

from pyworkflow.utils import Message
from pyworkflow.protocol import params
from pwem.convert.atom_struct import toCIF, AtomicStructHandler, addScipionAttribute
from pwem.protocols import EMProtocol
from pwem.objects import AtomStruct

from pwchem.objects import SequenceChem, SetOfStructROIs, StructROI, SetOfSequenceROIs, SequenceROI, Sequence
from pwchem.utils import *
from pwchem.constants import MGL_DIC

class ProtCalculateSASA(EMProtocol):
    """
    AI Generated:

    This protocol calculates the Solvent Accessible Surface Area (SASA) of a protein structure
    (AtomStruct) and optionally maps the resulting accessibility values onto the sequence.

    SASA is a structural property that describes how exposed each atom or residue is to the
    solvent, and it is widely used to study protein folding, stability, and interaction sites.

    Workflow
    --------
    1. Input a protein structure (AtomStruct).
    2. Clean the structure by removing heteroatoms and optionally water molecules.
    3. Run an external SASA calculation tool on the cleaned PDB structure.
    4. Read the resulting SASA values per residue/atom.
    5. Map SASA values back onto the structure.
    6. Generate an annotated CIF file containing SASA as a structural attribute.
    7. Optionally extract the protein sequence with per-residue SASA values.

    SASA Calculation
    ----------------
    - SASA values are computed for each residue/atom in the input structure.
    - Results are stored in a plain text file with identifiers and numeric values.
    - Each value represents the solvent exposure of a structural position.

    Output Structure Annotation
    --------------------------
    - The output is a CIF structure file.
    - Each residue/atom includes an additional attribute:
        - SASA (Solvent Accessible Surface Area)
    - This allows visualization and downstream analysis in structural tools.

    Optional Sequence Output
    -----------------------
    If enabled, the protocol also produces a sequence object where:
    - The amino acid sequence of a selected chain is extracted.
    - Each residue is associated with its SASA value.
    - Values are stored as sequence attributes for further analysis.

    Input
    -----
    AtomStruct:
        Protein structure to analyze.

    Output
    ------
    outputAtomStruct:
        CIF structure annotated with SASA values.

    outputSequence (optional):
        Sequence of a selected chain with per-residue SASA annotations.

    outputStructROIs (optional):
        SetOfStructROIs with a single ROI made of the residues whose relative SASA is above the
        cutoff (default 0.4, as in the HADDOCK tutorials). Relative SASA is the residue SASA divided
        by its maximum possible SASA (Tien et al. 2013), so it may differ slightly from the
        side-chain relative accessibility reported by other tools.

    outputSeqROIs (optional):
        SetOfSequenceROIs of the selected chain with one ROI per consecutive stretch of exposed
        residues (positions in the chain sequence), so it can be operated with other sequence ROIs
        (e.g. antibody CDRs) in "Operate sequence ROIs". Requires a single chain (the selected one,
        or the only chain of the structure).

    Use Cases
    ---------
    - Identification of solvent-exposed residues
    - Detection of potential binding sites
    - Protein–protein interaction analysis
    - Structural stability and folding studies
    - Feature extraction for downstream modeling
    """
    _label = 'Calculate SASA'
    _ATTRNAME = 'SASA'
    _OUTNAME = 'outputAtomStruct'
    _ROINAME = 'outputStructROIs'
    _SEQROINAME = 'outputSeqROIs'
    _possibleOutputs = {_OUTNAME: AtomStruct, _ROINAME: SetOfStructROIs, _SEQROINAME: SetOfSequenceROIs}

    # -------------------------- DEFINE param functions ----------------------
    def _defineParams(self, form):
        """ """
        form.addSection(label=Message.LABEL_INPUT)
        group = form.addGroup('Input')
        group.addParam('inputAtomStruct', params.PointerParam, pointerClass='AtomStruct',
                      allowsNull=False, label="Input AtomStruct: ",
                      help='Select the AtomStruct object where the structural ROIs will be defined')

        group = form.addGroup('Sequence accessibility regions')
        group.addParam('extractSequence', params.BooleanParam, default=False,
                      label='Extract sequence with accesibility values: ',
                      help='Whether to output sequence with the accesibility values stored')
        group.addParam('chain_name', params.StringParam, condition='extractSequence',
                       label='Structure chain:', help="Chain of the structure to extract ")

        group = form.addGroup('Exposed residues cutoff')
        group.addParam('applyCutoff', params.BooleanParam, default=False,
                       label='Select exposed residues with a SASA cutoff: ',
                       help='Whether to output a structural ROI with the residues whose relative SASA '
                            'is above the cutoff, to be used as input of other protocols (e.g. docking restraints)')
        group.addParam('sasaCutoff', params.FloatParam, default=0.4, condition='applyCutoff',
                       label='Relative SASA cutoff: ',
                       help='Residues with a relative SASA (residue SASA / maximum residue SASA) above '
                            'this value are kept. 0.4 is the default used in the HADDOCK tutorials.')
        group.addParam('roiChain', params.StringParam, default='', condition='applyCutoff',
                       label='Structure chain:',
                       help='Chain whose exposed residues are selected. If empty, all the chains are used.')

    # --------------------------- STEPS functions ------------------------------
    def _insertAllSteps(self):
        # Insert processing steps
        self._insertFunctionStep('calculateSASAStep')
        self._insertFunctionStep('defineOutputStep')
        if self.applyCutoff.get():
            self._insertFunctionStep('defineExposedROIStep')

    def calculateSASAStep(self, inProt=True):
        outSASA = self.getSASAFile(inProt)
        if not os.path.exists(outSASA):
            inputAS = self.inputAtomStruct.get().getFileName()

            if inProt:
                inFile = os.path.abspath(self._getExtraPath('inpdb.pdb'))
            else:
                inFile = os.path.abspath(self.getProject().getTmpPath('inpdb.pdb'))
            # Removes HETATM (sometimes yield error in Biopython)
            cleanPDB(inputAS, inFile, waters=True, hetatm=True)

            calculate_SASA(inFile, outSASA)

    def defineExposedROIStep(self):
        inFile = os.path.abspath(self._getExtraPath('inpdb.pdb'))
        if not os.path.exists(inFile):
            cleanPDB(self.inputAtomStruct.get().getFileName(), inFile, waters=True, hetatm=True)
        calculate_relative_SASA(inFile, self.getRelSASAFile())

        chain, cutoff = self.getROIChain(), self.sasaCutoff.get()
        exposed = [res for res, val in self.getRelSASADic().items()
                   if val > cutoff and (not chain or res.split(':')[0] == chain)]
        if not exposed:
            self.warning('No residues with relative SASA above {}{}. No ROI was generated.'.
                         format(cutoff, ' in chain {}'.format(chain) if chain else ''))
            return

        exposedSet = set(exposed)
        coords, atomIds, resIds = [], [], []
        struct = PDBParser(QUIET=True).get_structure('inpdb', inFile)[0]
        for ch in struct:
            for residue in ch:
                key = '{}:{}'.format(ch.get_id(), residue.get_id()[1])
                if key in exposedSet:
                    resIds.append('{}_{}'.format(ch.get_id(), residue.get_id()[1]))
                    for atom in residue:
                        coords.append(list(atom.get_coord()))
                        atomIds.append(str(atom.serial_number))

        for chId in sorted({r.split(':')[0] for r in exposed}):
            chRes = [r.split(':')[1] for r in exposed if r.split(':')[0] == chId]
            self.info('Chain {} - {} exposed residues (relative SASA > {}): {}'.
                      format(chId, len(chRes), cutoff, ','.join(chRes)))

        pocketFile = self._getExtraPath('pocketFile_exposed.cif')
        createPocketFile(coords, 1, pocketFile)
        roi = StructROI(pocketFile, proteinFile=None, pClass='SASA')
        roi.setProteinFile(inFile)
        roi.setContactAtoms('-'.join(atomIds))
        roi.setContactResidues('-'.join(resIds))
        roi.setVolume(roi.getPocketVolume())
        roi.setObjLabel('Exposed residues (relSASA > {})'.format(cutoff))
        roi.setObjComment('{} residues with relative SASA above {}'.format(len(resIds), cutoff))

        outROIs = SetOfStructROIs(filename=self._getPath('StructROIs.sqlite'))
        outROIs.append(roi)
        outROIs.buildPDBhetatmFile()
        self._defineOutputs(**{self._ROINAME: outROIs})
        self._defineSourceRelation(self.inputAtomStruct, outROIs)
        self.defineExposedSeqROIs(inFile, exposedSet)

    def defineExposedSeqROIs(self, inFile, exposedSet):
        chain = self.getSeqROIChain(inFile)
        if not chain:
            self.warning('Sequence ROIs were not generated: select a single structure chain to define them')
            return

        residues = list(PDBParser(QUIET=True).get_structure('inpdb', inFile)[0][chain].get_residues())
        seqStr = ''.join(seq1(res.get_resname()) for res in residues)
        relDic = self.getRelSASADic()
        positions = [i + 1 for i, res in enumerate(residues) if '{}:{}'.format(chain, res.get_id()[1]) in exposedSet]
        if not positions:
            return

        seqName = '{}_{}'.format(getBaseName(self.inputAtomStruct.get().getFileName()), chain)
        seqObj = Sequence(sequence=seqStr, name=seqName, id=seqName, isAminoacids=True)
        outSeqROIs = SetOfSequenceROIs(filename=self._getPath('sequenceROIs.sqlite'))
        for group in groupConsecutiveIdxs(positions):
            vals = [relDic['{}:{}'.format(chain, residues[i - 1].get_id()[1])] for i in group]
            roiId = 'exposed_{}-{}'.format(group[0], group[-1])
            roiSeq = Sequence(sequence=seqStr[group[0] - 1:group[-1]], name=roiId, id=roiId, isAminoacids=True)
            roi = SequenceROI(sequence=seqObj, seqROI=roiSeq, roiIdx=group[0], roiIdx2=group[-1])
            roi.setType('Exposed')
            roi._meanRelSASA = Float(sum(vals) / len(vals))
            outSeqROIs.append(roi)

        self._defineOutputs(**{self._SEQROINAME: outSeqROIs})
        self._defineSourceRelation(self.inputAtomStruct, outSeqROIs)

    def defineOutputStep(self):
        inpStruct = self.inputAtomStruct.get()
        outStructFileName = self._getPath('outputStructureSASA.cif')
        # Write conservation in a section of the output cif file
        ASH = AtomicStructHandler()

        sasaDic = self.getSASADic()
        inpAS = toCIF(self.inputAtomStruct.get().getFileName(), self._getTmpPath('inputStruct.cif'))
        cifDic = ASH.readLowLevel(inpAS)
        cifDic = addScipionAttribute(cifDic, sasaDic, self._ATTRNAME)
        ASH._writeLowLevel(outStructFileName, cifDic)

        AS = AtomStruct(filename=outStructFileName)
        self._defineOutputs(outputAtomStruct=AS)

        if self.extractSequence.get():
            inChain = self.getChain()
            if inChain:
                inFile = inpStruct.getFileName()
                ASH.read(inFile)
                outStr = str(ASH.getSequenceFromChain(modelID=0, chainID=inChain))

                outSeq = SequenceChem(name='{}_{}'.format(getBaseName(inFile), inChain),
                                      sequence=outStr, id='{}_{}'.format(getBaseName(inFile), inChain),
                                      attributesFile=self._getExtraPath('sequenceAttributes.txt'))
                outSeq.addAttributes({'SASA': self.getSASAChainValues(inChain)})

                self._defineOutputs(outputSequence=outSeq)


    # --------------------------- INFO functions -----------------------------------
    def _summary(self):
        summary = []
        return summary

    def _methods(self):
        methods = []
        return methods

    def _validate(self):
        errors = []
        if self.applyCutoff.get() and not 0 <= self.sasaCutoff.get() <= 1.5:
            errors.append('The relative SASA cutoff should be a value between 0 and 1.5')
        return errors

    # --------------------------- UTILS functions -----------------------------------
    def getSASAFile(self, inProt=True):
        if inProt:
            inFile = self._getPath('sasa.txt')
        else:
            inFile = self.getProject().getTmpPath('sasa.txt')
        return os.path.abspath(inFile)

    def getSASAChainValues(self, chain):
        vals, sasaDic = [], self.getSASADic()
        for res, val in sasaDic.items():
            if res.split(':')[0] == chain:
                vals.append(val)
        return vals

    def getRelSASARows(self):
        """Rows (chain, resNum, resName, SASA, relative SASA) for every residue with a reference maximum SASA"""
        struct = PDBParser(QUIET=True).get_structure('inpdb', os.path.abspath(self._getExtraPath('inpdb.pdb')))[0]
        sasaDic, rows = self.getSASADic(), []
        for chain in struct:
            for residue in chain:
                key = '{}:{}'.format(chain.get_id(), residue.get_id()[1])
                maxAsa = MAX_ASA_TIEN2013.get(residue.get_resname())
                if maxAsa and key in sasaDic:
                    rows.append((chain.get_id(), residue.get_id()[1], residue.get_resname(),
                                 sasaDic[key], sasaDic[key] / maxAsa))
        return rows

    def getRelSASAFile(self):
        return os.path.abspath(self._getExtraPath('sasa_relative.txt'))

    def getRelSASADic(self):
        relDic = {}
        with open(self.getRelSASAFile()) as fIn:
            for line in fIn:
                relDic[line.split()[0]] = float(line.split()[1])
        return relDic

    def getSeqROIChain(self, inFile):
        chain = self.getROIChain()
        if chain:
            return chain
        chains = [ch.get_id() for ch in PDBParser(QUIET=True).get_structure('inpdb', inFile)[0]]
        return chains[0] if len(chains) == 1 else ''

    def getROIChain(self):
        value = self.roiChain.get()
        if not value:
            return ''
        try:
            return json.loads(value)['chain']
        except ValueError:
            return value.strip()

    def getSASADic(self):
        sasaDic = {}
        with open(self.getSASAFile()) as fIn:
            for line in fIn:
                sasaDic[line.split()[0]] = float(line.split()[1])
        return sasaDic

    def getChain(self):
      chainJson = self.chain_name.get()
      if chainJson:
          chain = json.loads(chainJson)['chain']
      else:
          chain = ''
      return chain
