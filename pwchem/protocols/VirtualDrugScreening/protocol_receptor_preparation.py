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
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************
import os, json, shutil

from pyworkflow.protocol import params
from pwem.objects.data import AtomStruct
from pwem.protocols import EMProtocol

from pwchem.utils import cleanPDB, getBaseName, removeStartWithLines, renameChains, getChainSegments, getRenamedSegments, \
  defaultChainName, PDB_CHAIN_FORMATS, CIF_CHAIN_FORMATS, parseRenumberStarts
from pwchem import Plugin as pwchemPlugin
from pwchem.constants import OPENBABEL_DIC

class ProtChemPrepareReceptor(EMProtocol):
    """
    AI Generated:

This protocol is used to prepare protein receptor structures for molecular
modeling tasks such as docking, virtual screening, and pharmacophore-based
analysis.

It performs a systematic cleaning and optional repair of an input macromolecular
structure to ensure compatibility with downstream computational chemistry tools.

Overview
--------
Protein structures obtained from experimental sources (e.g. PDB files) often
contain artifacts such as:

- Crystallographic water molecules
- Co-crystallized ligands (HETATM records)
- Missing atoms or residues
- Non-standard amino acids
- Inconsistent chain annotations

This protocol standardizes and cleans the input receptor structure while
preserving user-defined biological components.

Workflow
--------
The receptor preparation pipeline consists of three main stages:

0. Optional chain renaming
   - Rename selected chains (e.g. a B/C complex to A/B)
   - Disambiguate chains sharing the same ID (e.g. two chains A -> A, B)
   - With no chain listed, all chains are renamed sequentially (A, B, C...)

1. Optional structure repair (PDBFixer stage)
   - Addition of missing atoms (heavy atoms, hydrogens, or all atoms)
   - Addition of missing residues
   - Replacement of non-standard amino acids
   - Optional post-fix cleanup of unwanted HETATM entries

2. Structural cleaning and filtering
   - Removal of water molecules
   - Removal of ligands and heteroatoms (HETATM records)
   - Optional retention of selected heteroatom groups
   - Optional selection of specific chains or model-chain pairs
   - Application of custom filtering rules via parsing utilities

Chain and Ligand Selection
--------------------------
Users can restrict the receptor to specific structural components:

- Chain filtering:
  Only selected chains (or model-chain combinations) are retained,
  enabling focused receptor preparation for specific binding sites.

- Heteroatom control:
  Users may remove all HETATM records or selectively preserve certain
  cofactors or ligands by specifying residue identifiers.

PDBFixer Integration
--------------------
When enabled, the protocol uses PDBFixer to improve structural completeness:

- Adds missing atoms (all, heavy, hydrogens, or none)
- Reconstructs missing residues
- Replaces non-standard residues with canonical amino acids
- Produces a repaired intermediate structure before cleaning

Optional extra cleaning ensures removal of incorrectly labeled HETATM entries
after repair.

Output
------
- outputStructure:
    A cleaned and optionally repaired AtomStruct object representing the
    prepared receptor.

    The output structure is:
    - Free of unwanted waters and ligands (if selected)
    - Optionally chain-filtered
    - Standardized for downstream modeling workflows
    - Compatible with docking and scoring pipelines

Key Features
------------
- Flexible receptor cleaning and filtering
- Optional structural repair via PDBFixer
- Chain- and residue-level selection control
- Support for multiple input structural formats (PDB, MOL2, PDBQT, etc.)
- Integration with OpenBabel and Scipion workflows

Use Cases
---------
- Preparation of protein targets for molecular docking
- Standardization of experimental PDB structures
- Cleaning structures for pharmacophore modeling
- Preprocessing step for virtual screening pipelines

Notes
-----
- Over-cleaning may remove biologically relevant cofactors if not carefully configured
- PDBFixer results depend on the completeness of the input structure
- Chain selection requires correct model-chain annotation in the input file
"""
    _label = 'target preparation'
    _program = ""
    def defineCleanParams(self, form, w=True, h=True, hk=True, c=True, a=False, r=False):
      cGroup = form.addGroup('Clean Structure File')
      if w:
          cGroup.addParam("waters", params.BooleanParam,
                         label='Remove waters: ', default=True, important=True,
                         help='Remove all waters molecules from a pdb file')
      if h:
          cGroup.addParam("HETATM", params.BooleanParam,
                         label='Remove ligands HETATM: ', default=True, important=True,
                         help='Remove all ligands and HETATM contained in the protein')
      if hk:
          cGroup.addParam('het2keep', params.StringParam, condition='HETATM', default='',
                         label='Heteroatom residues to keep: ', expertLevel=params.LEVEL_ADVANCED,
                         help='Specify specific heteroatom residues to keep')
      if c:
          cGroup.addParam("rchains", params.BooleanParam,
                         label='Select specific chains: ', default=False, important=True,
                         help='Keep only the chains selected')

          cGroup.addParam("chain_name", params.StringParam,
                         label="Keep chains: ", important=True, condition="rchains==True",
                         help="Select the chain(s) you want to keep in the structure. If chains are renamed, "
                              "the original chains are listed together with their new names, so a chain can "
                              "be kept and renamed with the name of a removed one (e.g. keep only chain B "
                              "renamed to A)")
      if a:
          cGroup.addParam("remAltloc", params.BooleanParam,
                         label='Remove alternate locations: ', default=False, expertLevel=params.LEVEL_ADVANCED,
                         help='Keep a single conformation (altloc A) of the atoms with alternate locations, '
                              'removing side-chain duplications present in some high-resolution structures')
      if r:
          cGroup.addParam("renumber", params.BooleanParam,
                         label='Renumber residues: ', default=False, expertLevel=params.LEVEL_ADVANCED,
                         help='Renumber the residues of each chain consecutively and remove insertion codes. '
                              'The numbering will no longer match the original structure')
          cGroup.addParam("renumberStart", params.StringParam, default='1', condition='renumber',
                         label='First residue number: ', expertLevel=params.LEVEL_ADVANCED,
                         help='Number of the first residue of each chain after renumbering.\n'
                              '- A single number applies to all chains, e.g. "1".\n'
                              '- Per chain, as "chain:number" separated by commas, e.g. "A:2, B:1". Chains not '
                              'listed start at 1. Use the chain names after renaming.\n'
                              'Useful when the structure lacks the first residue(s) of the reference sequence: '
                              'e.g. an RBD starting at N334 instead of T333 should start at 2 to keep the same '
                              'numbering as the RBDs that start at T333')
      return cGroup

    def _defineParams(self, form):
        form.addSection(label='Input')
        form.addParam('inputAtomStruct', params.PointerParam, pointerClass="AtomStruct",
                      label='Atomic Structure: ', allowsNull=False,
                      help='It must be in pdb,mol2,pdbq,pdbqs,pdbqt format, you may use Schrodinger convert to change it')

        self.defineRenameParams(form)

        pGroup = form.addGroup('PDBFixer')
        pGroup.addParam("usePDBFixer", params.BooleanParam, label='Use PDBFixer: ', default=False, important=True,
                        help='Whether to use PDBFixer to replace nonstandard residues or add missing atoms.')
        pGroup.addParam('addAtoms', params.EnumParam, default=0, condition="usePDBFixer",
                        label="Add missing atoms: ", choices=['All', 'Heavy', 'Hydrogen', 'None'],
                        help='Use PDBFixer to add the missing atoms specified in the PDB atomic structure')
        pGroup.addParam('addRes', params.BooleanParam, default=True,
                        label="Add missing residues: ", condition="usePDBFixer",
                        help='Use PDBFixer to add missing residues')
        pGroup.addParam('repNonStd', params.BooleanParam, default=False,
                        label="Replace non-standard residues: ", condition="usePDBFixer",
                        help='Use PDBFixer to replace nonstandard residues with standard equivalents')

        pGroup.addParam('extraClean', params.BooleanParam, default=False, condition="usePDBFixer",
                        label='Perform extra cleaning after PDBFixer: ', expertLevel=params.LEVEL_ADVANCED,
                        help='Perform extra cleaning round after PDBFixer has been used. Sometimes, PDBFixer will '
                             'point out some HETATMS that were originally labeled as ATOM.')

        self.defineCleanParams(form, a=True, r=True)

    def defineRenameParams(self, form):
        rGroup = form.addGroup('Rename chains')
        rGroup.addParam('renameChains', params.BooleanParam, default=False, important=True,
                        label='Rename chains: ',
                        help='Rename the chains of the structure before any other step. Useful for complexes with '
                             'unusual chain IDs (e.g. B and C) or with several chains sharing the same ID '
                             '(e.g. two chains A).\nIf the rename list is empty, all chains are renamed '
                             'sequentially (first chain A, second B...).\nChain selection and the rest of '
                             'the steps use the new chain names.')
        rGroup.addParam('chainToRename', params.StringParam, default='', condition='renameChains',
                        label='Chain to rename: ',
                        help='Select a chain of the structure, listed in file order. Chains sharing an ID '
                             'are listed separately. Heteroatoms (ligands, waters) with that chain ID '
                             'are renamed together with it.')
        rGroup.addParam('newChainName', params.StringParam, default='', condition='renameChains',
                        label='New chain name: ',
                        help='New ID for the selected chain. By default the first chain is named A, '
                             'the second B and so on. PDB files only accept one-character IDs.')
        rGroup.addParam('addRename', params.LabelParam, condition='renameChains',
                        label='Add chain renaming: ',
                        help='Add the chain and its new name to the list')
        rGroup.addParam('renameList', params.TextParam, default='', condition='renameChains',
                        label='Chains to rename: ',
                        help='List of chains to rename and their new names. Chains not listed keep their '
                             'name. If empty, all chains are renamed sequentially (A, B, C...).')
        return rGroup

    def _insertAllSteps(self):
        if self.renameChains.get():
          self._insertFunctionStep(self.renameStep)
        if self.usePDBFixer.get():
          self._insertFunctionStep(self.pdbFixerStep)
        self._insertFunctionStep(self.preparationStep)
        self._insertFunctionStep(self.createOutputStep)

    def renameStep(self):
        inFile = os.path.abspath(self.inputAtomStruct.get().getFileName())
        renameChains(inFile, self.getRenamedFile(), self.getRenameDic(), self.getKeepSegments())

    def pdbFixerStep(self):
        addResStr = ' --add-residues' if self.addRes else ''
        repNStdStr = ' --replace-nonstandard' if self.repNonStd else ''
        addAtomsStr = self.getEnumText("addAtoms").lower()

        inFile = self.getInitialFile()
        outFile = self.getPdbfixerFile()
        args = f'{inFile} --add-atoms={addAtomsStr}{addResStr}{repNStdStr} --output {outFile}'
        pwchemPlugin.runOPENBABEL(self, 'pdbfixer', args=args, cwd=self._getExtraPath())

        if self.extraClean.get():
          removeStartWithLines(outFile, 'HETATM')

    def preparationStep(self):
        chainModelIds = None
        if self.rchains.get():
            chainJson = json.loads(self.chain_name.get())  # From wizard dictionary
            if 'segments' in chainJson:
                chainModelIds = None
            elif 'chain' in chainJson:
                chainModelIds = [f'{chainJson["model"]}-{chainJson["chain"].upper().strip()}']
            elif 'model-chain' in chainJson:
                chainModelIds = [mChain.strip() for mChain in chainJson["model-chain"].upper().split(',')]

        het2keep = self.het2keep.get().split(', ')

        if self.usePDBFixer.get():
            inFile = self.getPdbfixerFile()
        else:
            inFile = self.getInitialFile()
        cleanFile = self.getCleanedFile()
        cleanPDB(inFile, cleanFile, self.waters.get(), self.HETATM.get(), chainModelIds, het2keep, singleModel=0,
                 remAltloc=self.remAltloc.get(), renumber=self.renumber.get(),
                 renumberStart=parseRenumberStarts(self.renumberStart.get()))

    def createOutputStep(self):
        fnIn = self.getCleanedFile()
        fnOut = self.getPreparedFile(fnIn)
        shutil.copy(fnIn, fnOut)
        if os.path.exists(fnOut):
            target = AtomStruct(filename=os.path.relpath(fnOut))
            self._defineOutputs(outputStructure=target)
            self._defineSourceRelation(self.inputAtomStruct, target)

    def _validate(self):
        errors = []
        if self.rchains.get():
            try:
                json.loads(self.chain_name.get() or '')
            except ValueError:
                return ['"Select specific chains" is active but "Keep chains" is empty or invalid: select the '
                        'chain(s) to keep with its wizard, or disable "Select specific chains"']
        if self.renumber.get():
            try:
                parseRenumberStarts(self.renumberStart.get())
            except ValueError:
                errors.append(f'Invalid first residue number "{self.renumberStart.get()}": use a number (e.g. "2") '
                              f'or "chain:number" pairs separated by commas (e.g. "A:2, B:1")')
        if self.renameChains.get():
            inFile = self.inputAtomStruct.get().getFileName()
            ext = os.path.splitext(inFile)[1].lower()
            if ext not in PDB_CHAIN_FORMATS + CIF_CHAIN_FORMATS:
                errors.append(f'Chain renaming is only available for {PDB_CHAIN_FORMATS + CIF_CHAIN_FORMATS} '
                              f'structures, not for {ext}')
                return errors
            try:
                renameDic = self.getRenameDic()
            except (ValueError, KeyError, TypeError):
                return errors + ['Could not parse the list of chains to rename']

            segIds = [seg['segment'] for seg in getChainSegments(inFile)]
            for segIdx, newName in renameDic.items():
                if segIdx not in segIds:
                    errors.append(f'Chain {segIdx} to rename not found in the structure')
                if not newName or ' ' in newName:
                    errors.append(f'Invalid new name "{newName}" for chain {segIdx}')
                elif ext in PDB_CHAIN_FORMATS and len(newName) > 1:
                    errors.append(f'New name "{newName}" for chain {segIdx} is too long: PDB files only accept '
                                  f'one-character chain IDs')
            if errors:
                return errors

            try:
                keepSegments = self.getKeepSegments()
            except (ValueError, TypeError):
                return ['Could not parse the chains to keep']
            finalNames = {}
            for seg in getRenamedSegments(inFile, renameDic, keepSegments):
                if seg['type'] == 'polymer':
                    finalNames.setdefault(seg['newChain'], []).append(seg)
            for newName, segs in finalNames.items():
                if len(segs) > 1:
                    segStr = ', '.join([f'{s["segment"]} (original chain {s["chain"]}, {s["residues"]} residues)'
                                        for s in segs])
                    errors.append(f'Chains {segStr} would all be named "{newName}". Rename the other chain(s) '
                                  f'too, or use "Select specific chains" to keep only one of them')
        return errors

    def getKeepSegments(self):
        if not self.rchains.get() or not self.chain_name.get():
            return None
        chainJson = json.loads(self.chain_name.get())
        if 'segments' not in chainJson:
            return None
        return [int(segIdx) for segIdx in str(chainJson['segments']).split(',') if segIdx.strip()]

    def getRenameDic(self):
        renameDic = {}
        for line in (self.renameList.get() or '').split('\n'):
            if line.strip():
                lineDic = json.loads(line)
                renameDic[int(lineDic['segment'])] = lineDic['newChain'].strip()
        return renameDic

    def createElementLine(self):
        if not self.chainToRename.get():
            return ''
        segDic = json.loads(self.chainToRename.get())
        newName = (self.newChainName.get() or '').strip() or defaultChainName(segDic['segment'])
        return f'{{"segment": {segDic["segment"]}, "chain": "{segDic["chain"]}", "newChain": "{newName}"}}\n'

    def getRenamedFile(self):
        inFile = self.inputAtomStruct.get().getFileName()
        ext = os.path.splitext(inFile)[1]
        return os.path.abspath(os.path.join(self._getExtraPath(), f'{getBaseName(inFile)}_renamed{ext}'))

    def getInitialFile(self):
        if self.renameChains.get():
            return self.getRenamedFile()
        return os.path.abspath(self.inputAtomStruct.get().getFileName())

    def getPdbfixerFile(self):
        inFile = self.inputAtomStruct.get().getFileName()
        return os.path.abspath(os.path.join(self._getExtraPath(), f'{getBaseName(inFile)}.pdb'))

    def getCleanedFile(self):
        inFile = self.inputAtomStruct.get().getFileName()
        if self.usePDBFixer.get():
            ext = '.pdb'
        else:
            ext = os.path.splitext(inFile)[1]
        return os.path.abspath(os.path.join(self._getExtraPath(), f'{getBaseName(inFile)}{ext}'))

    def getPreparedFile(self, inFile):
        ext = os.path.splitext(inFile)[1]
        return os.path.abspath(os.path.join(self._getPath(), f'{getBaseName(inFile)}{ext}'))

    def getPymolBin(self):
        return pwchemPlugin.getEnvPath(OPENBABEL_DIC, 'bin/pymol')
