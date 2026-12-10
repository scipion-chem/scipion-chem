# -*- coding: utf-8 -*-
#  **************************************************************************
# *
# * Authors:     Carlos Oscar Sorzano (coss@cnb.csic.es)
# *              Daniel Del Hoyo Gomez (ddelhoyo@cnb.csic.es)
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
import gzip
import enum, io, pickle, os
import subprocess as sp
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB import PDBParser, MMCIFParser, MMCIFIO, Structure

import pyworkflow.object as pwobj
import pwem.objects.data as data

from scipy import spatial
from pwchem.utils import *
from pwchem.constants import *


class DatabaseID(data.EMObject):
  """ Database identifier """

  def __init__(self, **kwargs):
    data.EMObject.__init__(self, **kwargs)
    self.database = pwobj.String(kwargs.get('database', None))
    self.dbId = pwobj.String(kwargs.get('dbId', None))

  def getDbId(self):
    return self.dbId.get()

  def setDbId(self, value):
    self.dbId.set(value)

  def getDatabase(self):
    return self.database.get()

  def setDatabase(self, value):
    """Valid databases: pdb, uniprot, ... """
    self.database.set(value)

  def copyInfo(self, other, copyId=False):
    self.copyAttributes(other, 'database', 'dbId')
    if copyId:
      self.copyObjId(other)

class SetClass:
  def initSet(self, **kwargs):
      self._interactMols = pwobj.Pointer()
      self._interactScoresFile = pwobj.String(kwargs.get('interactScoreFile', None))
      self._scoreTypes = pwobj.String(kwargs.get('scoreTypes', ""))

  def getInteractMols(self):
      return self._interactMols.get()

  def getInteractMolsPointer(self):
      return self._interactMols

  def hasInteractMols(self):
      return self.getInteractMolsPointer() != pwobj.Pointer()

  def setInteractMols(self, mols=None):
      if mols.isPointer():
          self._interactMols.copy(mols)
      else:
          self._interactMols.set(mols)

  def getScoreTypes(self):
      if self._scoreTypes == "":
          return []
      return self._scoreTypes.get().split(",")

  def hasScoreTypes(self):
      return bool(self._scoreTypes)

  def setScoreTypes(self, scores=None):
      if scores is None:
          self._scoreTypes.set("")
      elif isinstance(scores, str):
          self._scoreTypes.set(scores)
      else:
          self._scoreTypes.set(",".join(map(str, scores)))

  def getInteractScoresDic(self, getDef=True):
      try:
          with open(self.getInteractScoresFile(), "r", encoding="utf-8") as f:
              data = json.load(f)

      except (json.JSONDecodeError, FileNotFoundError):
          if getDef:
              data = self._getDefaultInteractDic()
          else:
              data = {}

      return data

  def setInteractScoresDic(self, newData):
      prevData = self.getInteractScoresDic(getDef=False)
      for seqName, molDic in newData.items():
          if seqName not in prevData:
              prevData[seqName] = {}

          for molName, scoreDic in molDic.items():
              if molName not in prevData[seqName]:
                  prevData[seqName][molName] = {}

              prevData[seqName][molName].update(scoreDic)

      oFile = self.getInteractScoresFile()
      with open(oFile, "w", encoding="utf-8") as f:
          json.dump(prevData, f, indent=4)

  def updateScoreTypes(self):
      scoreNames = []
      intDic = self.getInteractScoresDic()
      for _, molDic in intDic.items():
          for _, scoreDic in molDic.items():
              for scoreName in scoreDic:
                  if scoreName not in scoreNames:
                      scoreNames.append(scoreName)
      self.setScoreTypes(scoreNames)

  def getInteractScoresFile(self):
      return self._interactScoresFile.get()

  def setInteractScoresFile(self, intFile):
      self._interactScoresFile.set(intFile)

  def _getData(self):
    if self.getInteractScoresFile():
      try:
        with open(self.getInteractScoresFile(), 'r', encoding='utf-8') as f:
          return json.load(f)
      except (FileNotFoundError, json.JSONDecodeError):
        return {}
    return {}


class SetOfDatabaseID(data.EMSet):
  """ Set of DatabaseIDs """
  ITEM_TYPE = DatabaseID
  FILE_TEMPLATE_NAME = 'setOfDatabaseIds%s.sqlite'

  def __init__(self, **kwargs):
    data.EMSet.__init__(self, **kwargs)


class SequenceChem(data.Sequence):
  def __init__(self, **kwargs):
    data.Sequence.__init__(self, **kwargs)
    self._attrFile = pwobj.String(kwargs.get('attributesFile', None))

  def __str__(self):
    return "SequenceChem (name = {})\n".format(self.getSeqName())

  def getAttrFile(self):
    return self._attrFile.get()

  def setAttrFile(self, value):
    self._attrFile.set(value)

  def addAttributes(self, attrDic):
    attrFile = self.getAttrFile()
    with open(attrFile, 'a') as f:
      for key, values in attrDic.items():
        f.write('{}: {}\n'.format(key, values))

  def getAttributesDic(self):
    attrDic = {}
    with open(self.getAttrFile()) as f:
      for line in f:
        key, values = line.split(':')
        attrDic[key.strip()] = eval(values.strip())
    return attrDic

class SetOfAtomStructsChem(data.SetOfAtomStructs, SetClass):
  def __init__(self, **kwargs):
    data.SetOfAtomStructs.__init__(self, **kwargs)
    self.initSet(**kwargs)
    self._interactingScoresFile = String(kwargs.get('interactingScoresFile', None))

  def _getDefaultInteractDic(self):
      return {struct.getFileName(): {} for struct in self}


class SetOfSequencesChem(data.SetOfSequences, SetClass):
  def __init__(self, **kwargs):
    data.SetOfSequences.__init__(self, **kwargs)
    self.initSet(**kwargs)
    self._aligned = pwobj.Boolean(kwargs.get('aligned', False))
    self._alignFile = pwobj.String(kwargs.get('alignFile', None))

  def createCopy(self, outputPath, copyInfo=False, copyItems=False, itemSelectedCallback=None, rowFilter=None):
      newSet = self.create(outputPath)
      if copyInfo:
        newSet.copyInfo(self)

      if copyItems:
        newSet.copyItems(self, itemSelectedCallback=itemSelectedCallback, rowFilter=rowFilter)

      return newSet

  def copyInfo(self, other, check=True):
    """ Copy basic information from other set of classes to current one.
    Check is True in case the copy is from a SetOfSeqeunces, which does not have the extra attributes"""
    extraAttrs = ['_aligned', '_alignFile', '_interactMols', '_interactScoresFile']
    extraAttrs = [a for a in extraAttrs if hasattr(other, a)]
    self.copyAttributes(other, *extraAttrs)

  def getSetPath(self):
    return os.path.abspath(self._mapperPath[0])

  def getSetDir(self):
    return os.path.dirname(self.getSetPath())

  def getAligned(self):
    return self._aligned.get()

  def setAligned(self, value):
    self._aligned.set(value)

  def getAlignmentFileName(self):
    return self._alignFile.get()

  def setAlignmentFileName(self, value):
    return self._alignFile.set(value)

  def convertEMBOSSformat(self, embossFormat, outputFile):
    from pwchem import Plugin
    clRun = '%s && ' % (Plugin.getEnvActivationCommand(BIOCONDA_DIC))
    clRun += 'seqret -sequence {} -osformat2 {} {}'. \
      format(self.getAlignmentFileName(), embossFormat, outputFile)

    subprocess.check_call(clRun, shell=True)
    return outputFile

  def __str__(self):
    alignStr = super().__str__()
    alignStr += ', aligned={}'.format(self._aligned.get())
    return alignStr

  def getSequenceNames(self):
    return [seq.getSeqName() for seq in self]

  def getInteractMolNames(self):
      data = self.getInteractScoresDic()
      molNames = set()
      for _, molDic in data.items():
          molNames.update([molName for molName, _ in molDic.items()])
      return list(molNames)

  def getInteractMolsNumber(self):
    n = 0
    if self.hasInteractMols():
      mols = self.getInteractMols()
      if isinstance(mols, SetOfSmallMolecules):
        n = len(mols)
      else:
        n = mols.getLength()
    return n


class SequenceVariants(data.EMFile):
  """A fasta file for a Protein ID"""

  def __init__(self, filename=None, **kwargs):
    data.EMFile.__init__(self, filename, **kwargs)
    self._sequence = None

  def __str__(self):
    return ("{} (id={}, numberOfVariants={})".format(self.getClassName(), self.getId(),
                                                     len(self.getMutationsInLineage())))

  def setSequence(self, sequenceObj):
    self._sequence = sequenceObj

  def getId(self):
    if type(self._sequence) == Sequence:
      return self._sequence.getId()

  def getSeqName(self):
    if type(self._sequence) == Sequence:
      return self._sequence.getSeqName()

  def setVariantsFileName(self, fnVars):
    self.setFileName(fnVars)

  def getVariantsFileName(self):
    return self.getFileName()

  def getSequence(self):
    if type(self._sequence) == Sequence:
      return self._sequence.getSequence()

  def getMutationsInLineage(self):
    fnVars = self.getVariantsFileName()
    var2mutDic = {}
    with open(fnVars) as f:
      for line in f:
        lineInfo = line.split(';')[0].strip()
        mut, varGroups = lineInfo.split()[0], lineInfo.split()[1:]
        for vGroup in varGroups:
          if vGroup.endswith(',') or vGroup.endswith('.'):
            vGroup = vGroup[:-1]
          for variant in vGroup.split('/'):
            if variant != 'and':
              if variant in var2mutDic:
                var2mutDic[variant] += [mut]
              else:
                var2mutDic[variant] = [mut]

    return var2mutDic

  def generateVariantLineage(self, selectedVariant):
    '''Perform the substitutions related to a variant'''
    varDic = self.getMutationsInLineage()
    mutList = varDic[selectedVariant]
    return self.performSubstitutions(mutList)

  def performSubstitutions(self, mutList):
    '''Perform substitutions in the sequence from a list as: ["L5F", "M89C", ...]'''
    sequence = self.getSequence()
    subsDic = {}
    for mutation in mutList:
      mutation = mutation.strip()
      mutIdx = getNumberFromStr(mutation)
      subsDic[int(mutIdx)] = mutation.split(mutIdx)[1]

    lettersSequence = list(sequence)
    for mutPos in subsDic:
      lettersSequence[mutPos - 1] = subsDic[mutPos]

    mutatedSequence = ''.join(lettersSequence)
    return mutatedSequence

  def exportToFile(self, outPath):
    if os.path.exists(outPath):
      os.remove(outPath)
    wholeSeq = self.getSequence()
    self._sequence.exportToFile(outPath)

    var2Mut = self.getMutationsInLineage()
    for var in var2Mut:
      tmpSeq = ['-'] * len(wholeSeq)
      for mut in var2Mut[var]:
        mut = mut.strip()
        mutIdx = getNumberFromStr(mut)
        tmpSeq[int(mutIdx) - 1] = mut.split(mutIdx)[1]
      tmpSeq = ''.join(tmpSeq)

      tmpSeqObj = Sequence(sequence=tmpSeq, id=var)
      tmpSeqObj.appendToFile(outPath, doClean=False)


class SmallMolecule(data.EMObject):
  """ Small molecule """

  def __init__(self, **kwargs):
    data.EMObject.__init__(self, **kwargs)
    self.smallMoleculeFile = pwobj.String(kwargs.get('smallMolFilename', None))
    self.poseFile = pwobj.String(kwargs.get('poseFile', None))  # File of position
    self._mappingFile = pwobj.String(kwargs.get('mappingFile', None))
    self.confId = pwobj.Integer(kwargs.get('confId', None))  # pocketID
    self.molName = pwobj.String(kwargs.get('molName', None))
    if not self.molName.get() or (self.molName.get() and self.molName.get().lower() == 'guess'):
      self.guessMolName()

    self.gridId = pwobj.Integer(kwargs.get('gridId', None))  # pocketID
    self.poseId = pwobj.Integer(kwargs.get('poseId', None))
    self.dockId = pwobj.Integer(kwargs.get('dockId', None))  # dockProtocol ID
    self._type = pwobj.String(kwargs.get('type', 'Standard'))

    self.proteinFile = pwobj.String(kwargs.get('proteinFile', None))  # to be used when each mol has diff receptor



  def __str__(self):
    s = '{} ({} molecule)'.format(self.getClassName(), self.getUniqueName())
    return s

  def getFileName(self):
    '''Original filename of the molecule prior to any docking'''
    return self.smallMoleculeFile.get()

  def setFileName(self, value):
    self.smallMoleculeFile.set(value)

  def getMolName(self):
    molName = self.molName.get()
    if not molName:
      molName = self.guessMolName()
    return molName

  def setMolName(self, value):
    self.molName.set(value)

  def guessMolName(self, useConfId=True):
    molName = None
    if self.getFileName():
      fBase = self.getFileName().split('/')[-1].split('.')[0]
      if self.getConfId() and useConfId:
        molName = '-'.join(fBase.split('-')[:-1])
      else:
        molName = fBase

      self.setMolName(molName)
    return molName

  def getMolBase(self):
    return self.getMolName()

  def getPoseFile(self):
    '''Filename of the molecule after docking'''
    return self.poseFile.get()

  def setPoseFile(self, value):
    return self.poseFile.set(value)

  def getMappingFile(self):
    '''Filename of the molecule after docking'''
    return self._mappingFile.get()

  def setMappingFile(self, value):
    return self._mappingFile.set(value)

  def setPoseId(self, value):
    return self.poseId.set(value)

  def getPoseId(self):
    return self.poseId.get()

  def getConfId(self):
    return self.confId.get()

  def setConfId(self, confId):
    self.confId.set(confId)

  def getGridId(self):
    return self.gridId.get()

  def setGridId(self, gridId):
    self.gridId.set(gridId)

  def getDockId(self):
    return self.dockId.get()

  def setDockId(self, value):
    self.dockId.set(value)

  def getEnergy(self):
    if hasattr(self, '_energy'):
      return self._energy.get()

  def setEnergy(self, value):
    if hasattr(self, '_energy'):
      self._energy.set(value)
    else:
      self._energy = pwobj.Float(value)

  def getConformersFileName(self):
    if hasattr(self, '_ConformersFile'):
      return self._ConformersFile.get()

  def getParamsFileName(self):
    if hasattr(self, '_ParamsFile'):
      return self._ParamsFile.get()

  def getPDBFileName(self):
    if hasattr(self, '_PDBFile'):
      return self._PDBFile.get()

  def setProteinFile(self, value):
    self.proteinFile.set(value)

  def getProteinFile(self):
    return self.proteinFile.get()

  def getMolClass(self):
    return self._type

  def setMolClass(self, value):
    self._type.set(value)



  def getUniqueName(self, grid=True, conf=True, pose=True, dock=True):
    name = self.getMolName()
    if self.getGridId() and grid:
      name = 'g{}_'.format(self.getGridId()) + name
    if self.getConfId() and conf:
      name += '-{}'.format(self.getConfId())
    if self.getPoseId() and pose:
      name += '_{}'.format(self.getPoseId())
    if self.getDockId() and dock:
      name += '_{}'.format(self.getDockId())
    return name

  def getAtomsPosDic(self, onlyHeavy=True, doMap=False):
    '''Returns a dictionary with the atoms coordinates:
        {atomId: [c1, c2, c3], ...}'''
    molFile = self.getFileName()
    if self.getPoseFile() != None:
      molFile = self.getPoseFile()

    posDic = {}
    if '.pdb' in molFile:
      numType = {}
      with open(molFile) as fIn:
        for line in fIn:
          if line.startswith('ATOM') or line.startswith('HETATM'):
            elements = splitPDBLine(line)
            atomId, coords = elements[2], elements[6:9]
            atomType = removeNumberFromStr(atomId)
            if atomType == atomId:
                if atomId not in numType:
                  numType[atomType] = 0

                numType[atomType] += 1
                atomId = '{}{}'.format(atomType, numType[atomType])

            if atomType != 'H' or not onlyHeavy:
              posDic[atomId] = list(map(float, coords))

    elif molFile.endswith('.mol2'):
      with open(molFile) as fIn:
        parse = False
        for line in fIn:
          if parse and line.startswith('@'):
            # finished
            return posDic

          if parse:
            elements = line.split()
            atomId, atomType, coords = elements[1], elements[5], elements[2:5]
            if atomType != 'H' or not onlyHeavy:
              posDic[atomId] = list(map(float, coords))

          elif line.startswith('@<TRIPOS>ATOM'):
            parse = True

    elif molFile.endswith('.sdf'):
      with io.open(molFile, encoding='cp1252') as fIn:
        numType = {}
        for i, line in enumerate(fIn):
          if i >= 4:
            elements = line.split()
            if len(elements) > 7:
              atomType, coords = elements[3], elements[:3]
              if atomType in numType:
                numType[atomType] += 1
              else:
                numType[atomType] = 1

              atomId = '{}{}'.format(atomType, numType[atomType])
              if atomType != 'H' or not onlyHeavy:
                posDic[atomId] = list(map(float, coords))
            else:
              break

    if doMap and self.getMapDic():
      mapDic = self.getMapDic()
      posDic = {mapDic[atomId]: posDic[atomId] for atomId in posDic}

    return posDic

  def getMapDic(self):
    mapDic = {}
    if self.getMappingFile():
      with open(self.getMappingFile()) as fIn:
        for line in fIn:
          sline = line.split()
          mapDic[sline[1]] = sline[0]
    return mapDic

  def mapLabels(self, probMol, mapBy='coords', distThres=0.1):
    '''Maps the labels of the reference molecule to other probe molecule, which must be the same and
        have the same positions. Returns a dic with the mapping'''
    mapDic = {}
    refCoords, probCoords = self.getAtomsPosDic(), probMol.getAtomsPosDic()
    if mapBy == 'coords':
      for refLabel in refCoords:
        for probLabel in probCoords:
          dist = calculateDistance(refCoords[refLabel], probCoords[probLabel])
          if dist <= distThres:
            mapDic[refLabel.upper()] = probLabel.upper()

    elif mapBy == 'order':
      for refLabel, probLabel in zip(refCoords, probCoords):
        mapDic[refLabel.upper()] = probLabel.upper()

    if len(mapDic) == len(refCoords):
      return mapDic
    print('Atom label mapping could not be completed correctly')

  def writeMapFile(self, probMol, mapBy='coords', overWrite=False, outFile=None, outDir=None):
    if not outFile:
      if not outDir:
        outDir = os.path.dirname(probMol.getFileName())
      outFile = os.path.join(outDir, 'mapping_{}.tsv'.format(self.getMolName()))

    if not os.path.exists(outFile) or overWrite:
      mapDic = self.mapLabels(probMol, mapBy)
      if mapDic:
        with open(outFile, 'w') as f:
          for refLabel in mapDic:
            f.write('{}\t{}\n'.format(refLabel, mapDic[refLabel]))
    return outFile


class SetOfSmallMolecules(data.EMSet):
  """ Set of Small molecules """
  ITEM_TYPE = SmallMolecule
  FILE_TEMPLATE_NAME = 'setOfSmallMolecules%s.sqlite'

  def __init__(self, **kwargs):
    data.EMSet.__init__(self, **kwargs)
    self._molClass = pwobj.String('Standard')
    self.proteinFile = pwobj.String(kwargs.get('proteinFile', None))
    self._docked = pwobj.Boolean(False)


  def __str__(self):
    s = '{} ({} items, {} class)'.format(self.getClassName(), self.getSize(), self.getMolClass())
    return s

  def clone(self):
    clone = self.getClass()()
    clone.copy(self, ignoreAttrs=[])
    return clone

  def copyInfo(self, other):
    self._molClass = other._molClass
    self.proteinFile = other.proteinFile
    self._docked = other._docked

  def getMolClass(self):
    return self._molClass.get()

  def updateMolClass(self):
    mClass = self.getMolClass()
    for mol in self:
      if mol.getMolClass() != mClass:
        if mClass == 'Standard':
          mClass = mol.getMolClass()
        else:
          mClass = 'Mixed'
          break
    self._molClass.set(mClass)

  def append(self, item, update=False):
    super().append(item)
    if update:
      self.updateMolClass()

  def getSetPath(self):
    return os.path.abspath(self._mapperPath[0])

  def getSetDir(self):
    return '/'.join(self.getSetPath().split('/')[:-1])

  def setProteinFile(self, value):
    value = os.path.relpath(value)
    self.proteinFile.set(value)

  def getProteinFile(self):
    return self.proteinFile.get()

  def getOriginalReceptorFile(self):
    return self.proteinFile.get()

  def isDocked(self):
    return self._docked.get()

  def setDocked(self, value=True):
    self._docked.set(value)


  def getUniqueMolNames(self):
    names = []
    for mol in self:
      names.append(mol.getUniqueName())
    return names

  def updateLigandsDic(self, outputLigandsDic, molSet, vType, oLabelSet='outputSmallMolecules'):
    '''Generates and updates a dictionary containing the indexes of the objects for each of the subsets found
        in the set for the viewer: based on set, molecule, pocket and single'''
    SINGLE, MOLECULE, POCKET, SET = 'single', 'molecule', 'pocket', 'set'
    if vType == SET:
      oLabel = oLabelSet
      outputLigandsDic[oLabel] = [mol.getObjId() for mol in molSet]
    else:
      for mol in molSet:
        curMol = mol.clone()
        if vType == SINGLE:
          oLabel = curMol.getUniqueName()
        elif vType == MOLECULE:
          oLabel = curMol.getMolName()
        elif vType == POCKET:
          oLabel = 'g_{}'.format(curMol.getGridId())

        if oLabel not in outputLigandsDic:
          outputLigandsDic[oLabel] = [curMol.getObjId()]
        else:
          outputLigandsDic[oLabel] += [curMol.getObjId()]
    return outputLigandsDic

  def getGroupIndexesPath(self, setLabel=None):
    setLabel = getBaseName(self.getSetPath()) if setLabel is None else setLabel
    return os.path.join(os.path.dirname(self.getSetPath()), f'{setLabel}_indexGroups.pickle')

  def saveGroupIndexes(self, setLabel=None, outputLigandsDic=None):
    '''Computes the subgroups dictionary and saves it into the corresponding file or saves it directly if passed'''
    setLabel = getBaseName(self.getSetPath()) if setLabel is None else setLabel
    outputLigandsDic = self.getGroupIndexes() if outputLigandsDic is None else outputLigandsDic
    indexFile = open(self.getGroupIndexesPath(setLabel), 'wb')
    pickle.dump(outputLigandsDic, indexFile)

  def getGroupIndexes(self, setLabel=None):
    '''Return the dictionary containing the subsets information as:
            {subGroupLabel: [subGroupIndexes]}
        Check if the pickle file containing it exists and loads it (if not compute) else, it generates it
        '''
    setLabel = getBaseName(self.getSetPath()) if setLabel is None else setLabel
    indexFile = self.getGroupIndexesPath(setLabel)
    if os.path.exists(indexFile):
      with open(indexFile, 'rb') as f:
        outputLigandsDic = pickle.load(f)
    else:
      outputLigandsDic = self.computeGroupIndexes(setLabel)
      self.saveGroupIndexes(setLabel, outputLigandsDic)
    return outputLigandsDic

  def computeGroupIndexes(self, setLabel=None):
    '''Generete the subgroup index dictionaries'''
    setLabel = getBaseName(self.getSetPath()) if setLabel is None else setLabel
    outputLigandsDic = {}
    for vType in ['single', 'molecule', 'pocket', 'set']:
      outputLigandsDic[vType] = self.updateLigandsDic({}, self, vType, oLabelSet=setLabel)
    return outputLigandsDic

  def getMolsFromIds(self, itemIds):
    '''Return a list of molecules '''
    mols, mapper = [], self._getMapper()
    for itemId in itemIds:
      mols.append(mapper.selectById(itemId).clone())
    self.close()
    return mols


class SmallMoleculesLibrary(data.EMObject):
  '''Small molecules library object to wrap a single small molecules file containing the whole library in SMI
    '''

  def __init__(self, **kwargs):
    data.EMObject.__init__(self, **kwargs)
    self.libraryFile = pwobj.String(kwargs.get('libraryFilename', None))
    self.origin = pwobj.String(kwargs.get('origin', None))
    self.length = pwobj.Integer(kwargs.get('length', None))
    self.headers = pwobj.List(objName='_headers')
    inHeaders = kwargs.get('headers', ['SMI', 'Name'])
    self.setHeaders(inHeaders)

  def __str__(self):
    length = self.getLength()
    if not length:
      length = self.calculateLength()

    s = f'{self.getClassName()} ({length} items, headers: {self.getHeaders()})'
    return s

  def calculateLength(self):
    inFile = self.getFileName()
    count = sum(1 for _ in open(inFile, 'rb'))
    self.setLength(count)
    return count

  def getLength(self):
    return self.length.get()

  def setLength(self, value):
    self.length.set(value)

  def getFileName(self):
    return self.libraryFile.get()

  def setFileName(self, value):
    self.libraryFile.set(value)
    self.calculateLength()

  def getSeparator(self):
    return '\t'

  def getLibraryMap(self, inverted=False, fullLine=False, lineDic=False):
    '''Returns a map dictionary as: {smi: name} or {name: smi} if inverted
        '''
    mapDic = {}
    for key, val in self.yieldLibraryMapItems(inverted, fullLine, lineDic):
        mapDic[key] = val
    return mapDic

  def yieldLibraryMapItems(self, inverted=False, fullLine=False, lineDic=False):
    with open(self.getFileName()) as f:
      for line in f:
        smi, name = line.split('\t')[0].strip(), line.split('\t')[1].strip()
        key = name if inverted else smi
        if not fullLine:
          val = smi if inverted else name
        else:
          if lineDic:
            val = {ki: vi for ki, vi in zip(self.getHeaders(), line.strip().split('\t'))}
          else:
            val = line.strip()
        yield key, val

  def getHeaders(self):
    hs = [h.get() for h in self.headers]
    return hs

  def setHeaders(self, headers):
    self.headers.clear()
    for head in headers:
      self.headers.append(pwobj.String(head))

  def validateSplit(self):
    maxMols = int(pwchemPlugin.getVar(MAX_MOLS_SET))
    return self.length.get() <= maxMols

  def splitInFiles(self, outDir, col=1):
    assert self.validateSplit(), WARNLIBBIG
    oFiles = []
    inFile = self.getFileName()
    with open(inFile) as f:
      for line in f:
        molName = line.split('\t')[col].replace(' ', '_').strip()

        oFile = os.path.join(outDir, f'{molName}.smi')
        with open(oFile, 'w') as fO:
          fO.write(line)

        oFiles.append(oFile)
    return oFiles

  def yieldLibraryValues(self, colIndexes, batchSize=1024):
    batch = []
    with open(self.getFileName()) as f:
      for line in f:
        row = line.split('\t')
        try:
          vals = [row[ci].strip() for ci in colIndexes]
          batch.append(vals)
        except (IndexError):
          continue

        if len(batch) >= batchSize:
          yield batch
          batch = []

      if batch:
        yield batch

class BindingSite(data.EMObject):
  """ Binding site """

  def __init__(self, **kwargs):
    data.EMObject.__init__(self, **kwargs)
    self.bindingSiteFile = pwobj.String(kwargs.get('bindingSiteFilename', None))
    self.structurePtr = None

  def getFileName(self):
    return self.bindingSiteFile.get()


class SetOfBindingSites(data.EMSet):
  """ Set of Binding sites """
  ITEM_TYPE = BindingSite
  FILE_TEMPLATE_NAME = 'setOfBindingSites%s.sqlite'
  EXPOSE_ITEMS = True

  def __init__(self, **kwargs):
    data.EMSet.__init__(self, **kwargs)


class SequenceROI(data.EMObject):
  """ Represent a sequence ROI"""

  def __init__(self, **kwargs):
    super().__init__(**kwargs)
    self._sequence = kwargs.get('sequence', None)  # Sequence object
    self._ROISequence = kwargs.get('seqROI', None)  # Sequence object
    self._roiIdx = Integer(kwargs.get('roiIdx', None))
    self._roiIdx2 = Integer(kwargs.get('roiIdx2', None))
    self._type = String(kwargs.get('type', None))

  def __str__(self):
    s = '{} (Idx: {}-{}, ROI: {})'.format(self.getClassName(), self.getROIIdx(), self.getROIIdx2(),
                                          self.getROISequence())
    return s

  def setSequence(self, sequenceObj):
    self._sequence = sequenceObj

  def getSequence(self):
    if type(self._sequence) == Sequence:
      return self._sequence.getSequence()

  def getId(self):
    if type(self._sequence) == Sequence:
      return self._sequence.getId()

  def getSeqName(self):
    if type(self._sequence) == Sequence:
      return self._sequence.getSeqName()

  def getROIId(self):
    return self._ROISequence.getId()

  def setROIId(self, roiId):
    self._ROISequence.setId(roiId)

  def getROIName(self):
    return self._ROISequence.getSeqName()

  def setROIName(self, roiName):
    self._ROISequence.setSeqName(roiName)

  def getROISequence(self):
    return self._ROISequence.getSequence()

  def setROISequence(self, seqObj):
    self._ROISequence.set(seqObj)

  def findROIIdx(self):
    # python idx starts with 0, sequences with 1
    return self.getSequence().find(self.getROISequence()) + 1

  def getROIIdx(self):
    return self._roiIdx.get()

  def setROIIdx(self, idx):
    self._roiIdx.set(idx)

  def getROIIdx2(self):
    return self._roiIdx2.get()

  def setROIIdx2(self, idx):
    self._roiIdx2.set(idx)

  def setROIIdxs(self, idxs):
    self.setROIIdx(idxs[0])
    self.setROIIdx2(idxs[1])

  def getROIIdxs(self):
    return [self._roiIdx.get(), self._roiIdx2.get()]

  def getROILength(self):
    return len(self.getROISequence())

  def setType(self, type):
    self._type.set(type)

  def getType(self):
    return self._type.get()


class SetOfSequenceROIs(data.EMSet):
  ITEM_TYPE = SequenceROI

  def __init__(self, **kwargs):
    data.EMSet.__init__(self, **kwargs)

  def __str__(self):
    s = '{} ({} items, sequence={})'.format(self.getClassName(), self.getSize(),
                                            self.getSequenceObj().getId())
    return s

  def getSetPath(self):
    return os.path.abspath(self._mapperPath[0])

  def getSetDir(self):
    return '/'.join(self.getSetPath().split('/')[:-1])

  def getSequenceObj(self):
    return self.getFirstItem()._sequence

  def getSequence(self):
    return self.getSequenceObj().getSequence()

  def exportToFile(self, outPath, mainSeq=True, minLen=None, maxLen=None):
    '''Export the whole set of sequence ROIs to a fasta file.
        If mainSeq, the whole sequence of the ROIs will first be written and the ROIs will be aligned to it.
        Else, only the ROIs, unaligned, will be written'''
    if os.path.exists(outPath):
      os.remove(outPath)
    if mainSeq:
      wholeSeqObj = self.getSequenceObj()
      wholeSeq = wholeSeqObj.getSequence()
      wholeSeqObj.exportToFile(outPath)
    for roi in self:
      roiSeq, roiIdx = roi.getROISequence(), roi.getROIIdx()
      if (not minLen or len(roiSeq) >= minLen) and (not maxLen or len(roiSeq) <= maxLen):
        if mainSeq:
          tmpSeq = ['-'] * len(wholeSeq)
          r1, r2 = roiIdx - 1, roiIdx - 1 + len(roiSeq)
          tmpSeq[r1:r2] = roiSeq
        else:
          tmpSeq = roiSeq

        tmpSeqObj = Sequence(sequence=''.join(tmpSeq), id=roi._ROISequence.getId())
        tmpSeqObj.appendToFile(outPath, doClean=False)


class MultiEpitope(SetOfSequenceROIs):
  ITEM_TYPE = SequenceROI

  def __init__(self, **kwargs):
    super().__init__(**kwargs)
    self._sequence = kwargs.get('sequence', None)

  def __str__(self):
    s = '{} ({} epitopes)'.format(self.getClassName(), self.countEpitopes())
    return s

  def countEpitopes(self):
    return len(self.getEpitopes())

  def getEpitopes(self):
    eps = []
    for item in self:
      if hasattr(item, '_type') and getattr(item, '_type') == 'Epitope':
        eps.append(item)
    return eps

  def getLinkers(self):
    links = []
    for item in self:
      if hasattr(item, '_type') and getattr(item, '_type') == 'Linker':
        links.append(item)
    return links

  def getMultiEpitopeSequence(self):
    s = ''
    for item in self:
      s += item.getROISequence()
    return s


class StructROI(data.EMFile):
  """ Represent a structural region of interest"""

  def __init__(self, filename=None, proteinFile=None, extraFile=None, pClass='Standard', **kwargs):
    self._class = String(pClass)
    if filename != None and extraFile != None:
      self.properties, self.pocketId = self.parseFile(extraFile, filename)
      kwargs.update(self.getKwargs(self.properties, POCKET_ATTRIBUTES_MAPPING))

    data.EMFile.__init__(self, filename, **kwargs)
    if hasattr(self, 'pocketId') and self.pocketId:
      self.setObjId(self.pocketId)
    self._proteinFile = String(proteinFile)
    self._extraFile = String(extraFile)
    self._nPoints = Integer(kwargs.get('nPoints', None))
    self._contactResidues = String(kwargs.get('contactResidues', None))
    self._contactAtoms = String(kwargs.get('contactAtoms', None))
    self._volume = Float(kwargs.get('volume', None))
    self._score = Float(kwargs.get('score', None))
    self._energy = Float(kwargs.get('energy', None))

    if hasattr(self, 'properties') and 'contactResidues' in self.properties:
      self.setContactResidues(self.properties['contactResidues'])
      self.setContactAtoms(self.properties['contactAtoms'])

    elif proteinFile != None:
      self.calculateContacts()

  def __str__(self):
    s = 'Structural ROI {}, {} class'.format(self.getObjId(), self.getPocketClass())
    return s

  # Attributes functions
  def getPocketClass(self):
    return str(self._class)

  def getNumberOfPoints(self):
    return self._nPoints

  def setNumberOfPoints(self, value):
    self._nPoints.set(value)

  def getContactResidues(self):
    return self._contactResidues

  def getDecodedCResidues(self):
    return self.decodeIds(self.getContactResidues())

  def setContactResidues(self, values):
    self._contactResidues.set(values)

  def getNumberOfContactResidues(self):
    return len(self.decodeIds(str(self._contactResidues)))

  def getContactAtoms(self):
    return self._contactAtoms

  def getDecodedCAtoms(self):
    return self.decodeIds(self.getContactAtoms())

  def setContactAtoms(self, values):
    self._contactAtoms.set(values)

  def getNumberOfContactAtoms(self):
    return len(self.decodeIds(str(self._contactAtoms)))

  def getVolume(self):
    return self._volume

  def setVolume(self, value):
    self._volume.set(value)

  def getScore(self):
    return self._score

  def setScore(self, value):
    self._score.set(value)

  def getEnergy(self):
    return self._score

  def setEnergy(self, value):
    self._score.set(value)

  def setProteinFile(self, value):
    self._proteinFile.set(value)

  def getProteinFile(self):
    return str(self._proteinFile)

  def getStructModel(self):
    protFile = self.getProteinFile()
    parser = PDBParser if protFile.endswith('.pdb') else MMCIFParser
    return parser().get_structure(getBaseName(protFile), protFile)[0]

  def getResidueType(self, resId, structModel):
      chain_id, resseq = resId.split("_")
      chain = structModel[chain_id]
      residue = chain[int(resseq)]
      return residue.get_resname()

  def getKwargs(self, props, am):
    nkwargs = {}
    for k in props:
      if k in am:
        nkwargs[am[k]] = props[k]
    return nkwargs

  def calculateContacts(self):
    cAtoms = self.buildContactAtoms(calculate=True)
    self.setContactAtoms(self.encodeIds(self.getAtomsIds(cAtoms)))
    self.setContactResidues(self.encodeIds(self.getResiduesIds(cAtoms)))

  # Complex pocket attributes functions
  def buildContactAtoms(self, calculate=False, maxDistance=5):
    '''Return the reported proteins atoms in contact with the structural ROI.
        If not reported, returns the protein atoms at less than 5A than any ROI point'''
    contactCodes = self.getContactAtoms()
    contactAtoms = []
    if str(contactCodes) != 'None' and not calculate:
      contactsIds = self.decodeIds(contactCodes)
      protAtoms = self.getProteinAtoms()
      for atom in protAtoms:
        atomId = atom.serial_number
        if str(atomId) in contactsIds:
          contactAtoms.append(atom)
    else:
      # Manually calculate the contacts
      pocketCoords = self.getPointsCoords()
      proteinAtoms = self.getProteinAtoms()
      proteinCoords = self.getProteinCoords()

      dists = spatial.distance.cdist(proteinCoords, pocketCoords)
      for i in range(len(proteinCoords)):
        if min(dists[i, :]) < maxDistance:
          contactAtoms.append(proteinAtoms[i])
    return contactAtoms

  def calculateMassCenter(self, weights=None):
    '''Calculates the center of mass of a set of points: [(x,y,z), (x,y,z),...]
        A weight for each point can be specified'''
    if weights == None:
      weights = self.getSpheresRadius()
      if weights == []:
        weights = None
    coords = self.getPointsCoords()
    return list(np.average(coords, axis=0, weights=weights))

  def getDiameter(self, radius=[]):
    '''Returning max distance of points found in the convex hull
        Possibility of adding radius to each row and column to calculate the diameter
        on spheres instead of points'''
    if radius == []:
      radius = self.getSpheresRadius()
    coords = np.array(self.getPointsCoords())
    if len(coords) > 3:
      cHullIndex = spatial.ConvexHull(coords).vertices
    else:
      cHullIndex = np.array(list(range(len(coords))))
    candidates = coords[cHullIndex]
    distMat = spatial.distance_matrix(candidates, candidates)
    if radius != []:
      distMat = self.addRadius(distMat, np.array(radius)[cHullIndex])
    i, j = np.unravel_index(distMat.argmax(), distMat.shape)

    return distMat[i, j]

  def getLimits(self):
    '''Returns the min and max coordinates for the 3 axis [(minX, maxX), (minY, maxY), (minZ, maxZ)]
    '''
    coords = np.array(self.getPointsCoords())
    minMax = [(np.min(coords[:, i]), np.max(coords[:, i])) for i in range(3)]
    return minMax

  def addRadius(self, dMat, radius):
    '''Add the radius of each alpha sphere to their corresponding row and column in the distances
        matrix'''
    for i in range(dMat.shape[0]):
      dMat[i, :] += radius[i]
      dMat[:, i] += radius[i]
    return dMat

  def getPocketVolume(self, mode=0):
    '''Return the pocket volume:
        0: getSurfaceConvexVolume (over protein contact points)
        1: reported volume
        2: getConvexVolume (over pocket points)
        '''
    if mode == 2:
      return self.getConvexVolume()
    elif mode == 1 and self.getVolume() != None:
      return self.getVolume()
    else:
      vol = self.getSurfaceConvexVolume()
      if vol:
        return vol
      else:
        return self.getConvexVolume()

  def getConvexVolume(self):
    '''Calculate the convex volume of the points forming the pocket'''
    coords = np.array(self.getPointsCoords())
    if len(coords) <= 3:
      return 0
    try:
      return spatial.ConvexHull(coords).volume
    except spatial.QhullError:
      # Too few points, or (near-)coplanar/collinear ones (common for pockets built from
      # only a handful of contacts), can't form a proper 3D hull.
      return 0

  def getSurfaceConvexVolume(self):
    '''Calculate the convex volume of the protein contact atoms'''
    cAtoms = self.buildContactAtoms()
    cCoords = self.getAtomsCoords(cAtoms)
    if len(cCoords) < 4:
      return len(cCoords)
    try:
      return spatial.ConvexHull(cCoords).volume
    except spatial.QhullError:
      return len(cCoords)

  def getSurfaceConvexArea(self):
    '''Calculate the convex area of the protein contact atoms'''
    cAtoms = self.buildContactAtoms()
    cCoords = self.getAtomsCoords(cAtoms)
    if len(cCoords) < 3:
      return len(cCoords)
    try:
      return spatial.ConvexHull(cCoords).area
    except spatial.QhullError:
      return len(cCoords)

  def getPocketBox(self):
    '''Return the coordinates of the 2 corners determining the box (ortogonal to axis) where the pocket fits in
        For example: ([-1,0,2], [2,5,4])'''
    coords = np.array(self.getPointsCoords())
    return coords.min(axis=0), coords.max(axis=0)

  # Utils functions
  def encodeIds(self, idList):
    return '-'.join(idList)

  def decodeIds(self, idStr):
    return str(idStr).split('-')

  def getProteinCoords(self):
    coords = []
    inFile = self.getProteinFile()
    parser = PDBParser if inFile.endswith(('.pdb', '.pdbqt')) else MMCIFParser
    kwargs = {"PERMISSIVE": True} if inFile.endswith(('.pdb', '.pdbqt')) else {}
    try:
        structModel = parser(**kwargs).get_structure(getBaseName(inFile), inFile)
        for atom in structModel.get_atoms():
          coords.append(atom.get_coord().tolist())
    except:
        try:
            cifDic = MMCIF2Dict(inFile)
            xs = cifDic.get('_atom_site.Cartn_x', [])
            ys = cifDic.get('_atom_site.Cartn_y', [])
            zs = cifDic.get('_atom_site.Cartn_z', [])
            coords = [[x, y, z] for x, y, z in zip(xs, ys, zs)]

        except:
            print(f'The input file {inFile} could not be parsed with bioPython')
    return coords

  def getProteinAtoms(self):
    '''Return the protein atoms as a dictionary with the values:
    '''
    atoms = []
    inFile = self.getProteinFile()
    parser = PDBParser if inFile.endswith(('.pdb', '.pdbqt')) else MMCIFParser
    structModel = parser(QUIET=True).get_structure(getBaseName(inFile), inFile)
    for atom in structModel.get_atoms():
      atoms.append(atom)

    return atoms

  def getAtomsCoords(self, atoms):
    coords = []
    for atom in atoms:
      coords.append(atom.get_coord())
    return coords

  def getAtomsIds(self, atoms):
    ids = []
    for atom in atoms:
      ids.append(str(atom.serial_number))
    ids = natural_sort(ids)
    return ids

  def buildResidueId(self, atom):
    res, chain = atom.get_parent(), atom.get_parent().get_parent()
    return f'{chain.id}_{res.get_id()[1]}'

  def getResiduesIds(self, atoms):
    ids = set([])
    for atom in atoms:
      resId = self.buildResidueId(atom)
      ids.add(resId)
    ids = natural_sort(list(ids))
    return ids

  def getPointsCoords(self):
    coords = []
    inFile = self.getFileName()

    if inFile.endswith(('.pdb', '.pqr')):
      with open(inFile) as f:
        for line in f:
          if line.startswith('ATOM') or line.startswith('HETATM'):
            l = splitPDBLine(line)
            coords.append(list(map(float, l[6:9])))
    else:
      cifD = MMCIF2Dict(inFile)
      for x, y, z in zip(cifD['_atom_site.Cartn_x'], cifD['_atom_site.Cartn_y'], cifD['_atom_site.Cartn_z']):
        coords.append((float(x), float(y), float(z)))

    return coords

  def getMostCentralResidues(self, n=2):
    cMass = self.calculateMassCenter()
    cAtoms = self.buildContactAtoms()

    closestResidues = self.getCloserResidues(cMass, cAtoms, n)
    return closestResidues

  def getCloserResidues(self, refCoord, atoms, n=2):
    '''Returns the atoms sorted as they are close to the reference coordinate'''
    dists = []
    for at in atoms:
      dists += [calculateDistance(refCoord, at.get_coord())]

    zippedLists = sorted(zip(dists, atoms))
    dists, atoms = zip(*zippedLists)
    residues = self.getAtomResidues(atoms)

    closestResidues = []
    for r in residues:
      if r not in closestResidues:
        closestResidues.append(r)
        if len(closestResidues) == n:
          return closestResidues
    return closestResidues

  def getAtomResidues(self, atoms):
    residues = []
    for at in atoms:
      residues.append(at.residueId)
    return residues

  def parseFile(self, extraFile, filename):
    if self.getPocketClass() == 'FPocket':
      props = {}
      atomsIds, residuesIds = [], []

      # Parsing contact residues and atoms
      cifDic = MMCIF2Dict(extraFile)
      for i, atomId in enumerate(cifDic['_atom_site.id']):
        atomsIds.append(atomId)
        asymId = "_atom_site.auth_asym_id" if "_atom_site.auth_asym_id" in cifDic else "_atom_site.label_asym_id"
        seqId = "_atom_site.auth_seq_id" if "_atom_site.auth_seq_id" in cifDic else "_atom_site.label_seq_id"
        residuesIds.append(f'{cifDic[asymId][i]}_{cifDic[seqId][i]}')
      residuesIds = list(set(residuesIds))
      props['contactAtoms'] = self.encodeIds(atomsIds)
      props['contactResidues'] = self.encodeIds(residuesIds)

      for sc in ' '.join(cifDic['_struct.pdbx_descriptor']).split(' - ')[1:]:
        props[sc.split(':')[0].strip()] = sc.split(':')[1].split()[0]

      pocketId = int(extraFile.split('pocket')[-1].split('_')[0])

    elif self.getPocketClass() == 'P2Rank':
      props = {}
      pocketId = int(filename.split('/')[-1].split('_')[1].split('.')[0])
      with open(extraFile) as f:
        keys = f.readline().split(',')
        for line in f:
          if int(line.split(',')[1]) == pocketId:
            values = line.split(',')

      for i, k in enumerate(keys):
        props[k.strip()] = values[i]

      props['contactResidues'] = props['residue_ids'].strip().replace(' ', '-')
      props['contactAtoms'] = props['surf_atom_ids'].strip().replace(' ', '-')
      pocketId = int(values[1])

    elif self.getPocketClass() == 'AutoLigand':
      props, i = {}, 1
      pocketId = int(filename.split('out')[1].split('.')[0])
      with open(extraFile) as f:
        for line in f:
          if i == pocketId:
            sline = line.split(',')
            # Volume
            props[sline[1].split('=')[0].strip()] = float(sline[1].split('=')[1].strip())
            # Energy/vol
            props[sline[2].strip()] = float(sline[3].split('=')[1].strip())
            if 'NumberOfClusters' in line:
              self.setNClusters(int(sline[4].split('=')[1].strip()))
          i += 1
      with open(filename) as f:
        npts, points = 0, []
        for line in f:
          line = line.split()
          points += [tuple(map(float, line[5:8]))]
          npts += 1
        props['nPoints'] = npts
        self.setAutoLigandPoints(points)

    elif self.getPocketClass() == 'SiteMap':
      props, pId = {}, 1
      pocketId = int(filename.split('_site_')[-1].split('_volpts.')[0])

      sumFile = os.path.join(os.path.dirname(extraFile), 'summary.log')
      if not os.path.exists(sumFile):
        sp.check_call(f'cat {extraFile} | grep "SiteScore" -A 1 > {sumFile}', shell=True)
      with open(sumFile) as fh:
        for line in fh:
          if line.startswith("SiteScore"):
            # SiteScore size   Dscore  volume  exposure enclosure contact  phobic   philic   balance  don/acc
            if pocketId == pId:
              keys = line.split()
              values = [float(x) for x in fh.readline().split()]
              props = dict(zip(keys, values))
            pId += 1

    else:
      props, pocketId = {}, None
    return props, pocketId

  def getStructureMaeFile(self):
    if hasattr(self, '_maeFile'):
      return self._maeFile.get()
    else:
      return None

  def setStructureMaeFile(self, value):
    if hasattr(self, '_maeFile'):
      self._maeFile.set(value)
    else:
      self._maeFile = String(value)

  def getAutoLigandPoints(self):
    if hasattr(self, '_adPoints'):
      return self._adPoints
    else:
      return None

  def setAutoLigandPoints(self, value):
    if hasattr(self, '_adPoints'):
      self._adPoints.set(value)
    else:
      self._adPoints = String(value)

  def incrNClusters(self):
    '''Increase in 1 the number of clusters which support a autoligand pocket'''
    self._nClusters.set(self.getNClusters() + 1)

  def getNClusters(self):
    if hasattr(self, '_nClusters'):
      return self._nClusters.get()
    else:
      return None

  def setNClusters(self, value):
    if hasattr(self, '_nClusters'):
      self._nClusters.set(value)
    else:
      self._nClusters = Integer(value)

  def getSpheresRadius(self):
    radius = []
    if self.getPocketClass() == 'FPocket':
      with open(str(self.getFileName())) as f:
        for line in f:
          if line.startswith('ATOM'):
            radius.append(float(line.split()[-1]))
    return radius


class SetOfStructROIs(data.EMSet, SetClass):
  ITEM_TYPE = StructROI

  def __init__(self, **kwargs):
    data.EMSet.__init__(self, **kwargs)
    self.initSet(**kwargs)
    self._pocketsClass = String(kwargs.get('pocketsClass', None))
    self._hetatmFile = String(kwargs.get('hetatmFile', None))
    self._interactingResiduesFile = String(kwargs.get('interactingResiduesFile', None))


  def __str__(self):
    s = '{} ({} items, {} class)'.format(self.getClassName(), self.getSize(), self.getPocketsClass())
    return s

  def copyInfo(self, other):
    self._hetatmFile = other._hetatmFile
    self._pocketsClass = other._pocketsClass
    self._interactMols = other._interactMols

  def _getDefaultInteractDic(self):
      return {roi.getFileName(): {} for roi in self}

  def getSetPath(self):
    return os.path.abspath(self._mapperPath[0])

  def getSetDir(self):
    return '/'.join(self.getSetPath().split('/')[:-1])

  def getProteinName(self):
    return self.getProteinFile().split('/')[-1].split('.')[0]

  def getProteinFile(self):
    return self.getFirstItem().getProteinFile()

  def getProteinSequencesDic(self, proteinFile=None):
      '''Returns the chains sequences for the protein file
      '''
      seqDic = {}
      from pwem.convert.atom_struct import AtomicStructHandler
      handler = AtomicStructHandler(proteinFile or self.getProteinFile())
      listChains, listRes = handler.getModelsChains()
      for chain in listChains[0]:
          seqDic[chain] = str(handler.getSequenceFromChain(0, chain))
      return seqDic

  def getProteinSequencesResIdsDic(self, proteinFile=None):
      '''Returns the chains residue IDs mapped to their index in the sequence:
      {'A': {101: 0, 102: 1, 103: 2, ...}}
      '''
      seqDic = {}
      from pwem.convert.atom_struct import AtomicStructHandler
      handler = AtomicStructHandler(proteinFile or self.getProteinFile())
      listChains, listRes = handler.getModelsChains()
      for chain, reses in listRes[0].items():
          seqDic[chain] = {resID[0]: i for i, resID in enumerate(reses)}

      return seqDic

  def getProteinHetatmFile(self):
      return self._hetatmFile.get()

  def setProteinHetatmFile(self, value):
    value = os.path.relpath(value)
    self._hetatmFile.set(value)

  def getInteractingResiduesFile(self):
      return self._interactingResiduesFile.get()

  def setInteractingResiduesFile(self, value):
    value = os.path.relpath(value)
    self._interactingResiduesFile.set(value)

  def getPocketsClass(self):
    return self._pocketsClass.get()

  def updatePocketsClass(self):
    pClass = self.getPocketsClass()
    for pocket in self:
      if pocket.getPocketClass() != pClass:
        if pClass == None:
          pClass = pocket.getPocketClass()
        else:
          pClass = 'Mixed'
          break
    self._pocketsClass.set(pClass)

  def append(self, item):
    super().append(item)
    self.updatePocketsClass()

  def loadStructure(self, inFile):
    """Read a structure from a PDB or CIF file and return a Biopython Structure object."""
    if inFile.endswith(".pdb"):
      parser = PDBParser(QUIET=True)
    elif inFile.endswith(".cif"):
      parser = MMCIFParser(QUIET=True)
    else:
      raise ValueError(f"Unsupported file format: {inFile}")

    return parser.get_structure(getBaseName(inFile), inFile)

  def mergeStructures(self, structures, oFile):
    """Merge multiple Biopython Structure objects into one."""
    # Create a new empty structure
    merged = Structure.Structure("merged")

    modelIndex = 0
    for struct in structures:
      for model in struct:
        model.id = modelIndex
        merged.add(model)
        modelIndex += 1

    io = MMCIFIO()
    io.set_structure(merged)
    io.save(oFile)

    return oFile

  def getProtocolId(self):
    return self.getFileName().split('/')[1].split('_')[0]

  def getHetatmFileProtId(self):
    protId = None
    atmFile = self.getProteinHetatmFile()
    if atmFile != None:
      protId = atmFile.split('_')[-2]
    return protId

  def buildPDBhetatmFile(self, suffix=''):
    protName = self.getProteinName()
    protFile = self.getProteinFile()
    ext = os.path.splitext(protFile)[1]
    protId = self.getProtocolId()

    outDir = self.getSetDir()
    outFile = os.path.join(outDir, f'{protName}{suffix}_{protId}_out{ext}')

    with open(outFile, 'w') as f:
      if ext in ('.pdb', '.pdbqt'):
          f.write(getRawPDBStr(protFile, ter=False))
          f.write(self.getPocketsPDBStr())
      else:
          cifDic = MMCIF2Dict(protFile)
          cifDic = filterCifCols(cifDic, CIF_DEF_COLS)

          maxId = max(map(int, cifDic['_atom_site.id']))
          for pocket in self:
              pockId = pocket.getObjId()
              for seqId, (x, y, z) in enumerate(pocket.getPointsCoords(), start=1):
                  maxId += 1

                  cifDic['_atom_site.id'].append(str(maxId))
                  cifDic['_atom_site.group_PDB'].append('HETATM')
                  cifDic['_atom_site.type_symbol'].append('C')
                  cifDic['_atom_site.label_atom_id'].append(f'C{seqId}')
                  cifDic['_atom_site.label_alt_id'].append('.')
                  cifDic['_atom_site.label_comp_id'].append('STP')
                  cifDic['_atom_site.label_asym_id'].append('A')
                  cifDic['_atom_site.label_entity_id'].append('1')
                  cifDic['_atom_site.label_seq_id'].append(str(pockId))
                  cifDic['_atom_site.Cartn_x'].append(str(x))
                  cifDic['_atom_site.Cartn_y'].append(str(y))
                  cifDic['_atom_site.Cartn_z'].append(str(z))
                  cifDic['_atom_site.auth_asym_id'].append('A')
                  cifDic['_atom_site.auth_seq_id'].append(str(pockId))
                  cifDic['_atom_site.pdbx_PDB_ins_code'].append('?')
                  cifDic['_atom_site.occupancy'].append('1.00')
                  cifDic['_atom_site.B_iso_or_equiv'].append('0.00')
                  cifDic['_atom_site.pdbx_PDB_model_num'].append('1')

          f.write(writeCifBlocks(cifDic))

    self.setProteinHetatmFile(outFile)
    return outFile

  def createPML(self, bBox=False):
    outHETMFile = os.path.abspath(self.getProteinHetatmFile())
    outExt = os.path.splitext(outHETMFile)[1]
    pmlFile = outHETMFile.replace('_out{}'.format(outExt), '.pml')

    # Creates the pml for pymol visualization
    with open(pmlFile, 'w') as f:
      if bBox:
        toWrite = FUNCTION_BOUNDING_BOX
        for pocket in self:
          minMaxCoords = pocket.getLimits()
          radius = [(minMax[1] - minMax[0]) * bBox for minMax in minMaxCoords]
          toWrite += PML_BBOX_STR_EACH.format([0, 1, 0], pocket.calculateMassCenter(), radius,
                                              'BoundingBox_' + str(pocket.getObjId()))
        f.write(PML_BBOX_STR_POCK.format(outHETMFile, toWrite))
      else:
        f.write(PML_STR.format(outHETMFile))

    return pmlFile

  def createSurfacePml(self, bBox=False):
    outHETMFile = os.path.abspath(self.getProteinHetatmFile())
    outExt = os.path.splitext(outHETMFile)[1]
    pmlFile = outHETMFile.replace('_out{}'.format(outExt), '_surf.pml')
    colors = createColorVectors(len(self))
    surfaceStr = ''
    for i, pock in enumerate(self):
      pId = pock.getObjId()
      surfAtomIds = str(list(map(int, pock.getDecodedCAtoms()))).replace(' ', '')
      surfaceStr += PML_SURF_EACH.format(pId, colors[i], pId, surfAtomIds, pId, pId)

    # Creates the pml for pymol visualization
    with open(pmlFile, 'w') as f:
      if bBox:
        toWrite = FUNCTION_BOUNDING_BOX
        for pocket in self:
          pDia = pocket.getDiameter()
          toWrite += PML_BBOX_STR_EACH.format([0, 1, 0], pocket.calculateMassCenter(),
                                              [pDia * bBox] * 3,
                                              'BoundingBox_' + str(pocket.getObjId()))
        f.write(PML_BBOX_STR_POCKSURF.format(outHETMFile, surfaceStr, toWrite))
      else:
        f.write(PML_SURF_STR.format(outHETMFile, surfaceStr))
    return pmlFile

  def createTCL(self):
    outHETMFile = os.path.abspath(self.getProteinHetatmFile())
    pqrFile = outHETMFile.replace('_out.cif', '.pqr')
    tclFile = outHETMFile.replace('_out.cif', '.tcl')
    with open(pqrFile, 'w') as f:
      for pocket in self:
        pqrF = pocket.getFileName().replace('.cif', '.pqr')
        pqrPocket = getRawPDBStr(pqrF, ter=False).strip()
        f.write(pqrPocket + '\n')
      f.write('TER\nEND')
    tclStr = TCL_STR % (outHETMFile, pqrFile)
    with open(tclFile, 'w') as f:
      f.write(tclStr)
    return tclFile

  def buildPocketsFiles(self, suffix='', tcl=False, bBox=False):
    outHETMFile = self.buildPDBhetatmFile(suffix)
    pmlFile = self.createPML(bBox=bBox)
    pmlFileSurf = self.createSurfacePml(bBox=bBox)
    if self.getPocketsClass() == 'FPocket' and tcl == True:
      self.createTCL()
    return outHETMFile, pmlFile, pmlFileSurf

  def getMAEFile(self):
    pock = self.getFirstItem()
    if hasattr(pock, '_maeFile'):
      return pock._maeFile.get()

  ######### Utils

  def getPocketsPDBStr(self):
      outStr = ''
      for i, pocket in enumerate(self):
          pocket.setObjId(i + 1)
          outStr += self.formatPocketStr(pocket)
      return outStr

  def formatPocketStr(self, pocket):
      outStr = ''
      numId, pocketFile = str(pocket.getObjId()), pocket.getFileName()
      ext = os.path.splitext(pocketFile)[1].lower()

      if ext == ".cif":
          rawStr = self.cifToPdbStr(pocketFile)
      else:
          rawStr = getRawPDBStr(pocketFile, ter=False)

      rawStr = rawStr.strip()
      if pocket.getPocketClass() in ['AutoLigand', 'AutoSite']:
          for line in rawStr.split('\n'):
              sline = splitPDBLine(line)
              replacements = ['HETATM', sline[1], 'APOL', 'STP', 'C', numId, *sline[6:-1], 'Ve']
              pdbLine = writePDBLine(replacements)
              outStr += pdbLine

      elif pocket.getPocketClass() == 'FPocket':
          structure = self.loadStructure(pocketFile)
          for model in structure:
              for chain in model:
                  for residue in chain:
                      for atom in residue:
                          x, y, z = atom.coord
                          replacements = [
                              'HETATM',
                              str(atom.get_serial_number()),
                              'APOL',
                              'STP',
                              'C',
                              str(numId),
                              x, y, z,
                              0.0,
                              0.0,
                              '',
                              'C'
                          ]
                          pdbLine = writePDBLine(replacements)
                          outStr += pdbLine
      elif pocket.getPocketClass() == 'SiteMap':
          for line in rawStr.split('\n'):
              line = line.split()
              replacements = ['HETATM', line[1], 'APOL', 'STP', 'C', numId, *line[5:-1], '', 'Ve']
              pdbLine = writePDBLine(replacements)
              outStr += pdbLine

      else:  # (P2Rank, ElliPro, Standard...)
          for line in rawStr.split('\n'):
              line = splitPDBLine(line)
              if line is None:
                  continue
              line[5] = numId
              cleaned = []
              for x in line:
                  if isinstance(x, str):
                      parts = x.split()
                      x = parts[-1] if parts else x
                  cleaned.append(x)
              line = cleaned

              pdbLine = writePDBLine(line)
              outStr += pdbLine

      return outStr

  def cifToPdbStr(self, cifFile):
      from Bio.PDB import MMCIFParser, PDBIO
      from io import StringIO

      parser = MMCIFParser(QUIET=True)
      structure = parser.get_structure('pocket', cifFile)

      io = PDBIO()
      io.set_structure(structure)

      stream = StringIO()
      io.save(stream)

      return stream.getvalue()

class MDSystem(data.EMFile):
  """A system atom structure (prepared for MD). Base class for Gromacs, Amber
        _topoFile: topology file
        _trjFile: trajectory file
        _ff: main force field
        _wff: water force field model"""

  def __init__(self, filename=None, **kwargs):
    super().__init__(filename=filename, **kwargs)
    self._topoFile = pwobj.String(kwargs.get('topoFile', None))
    self._trjFile = pwobj.String(kwargs.get('trjFile', None))
    self._minFile = pwobj.String(kwargs.get('minFile', None))
    self._ff = pwobj.String(kwargs.get('ff', None))
    self._wff = pwobj.String(kwargs.get('wff', None))

    self._ligName = pwobj.String(kwargs.get('ligName', 'LIG'))
    self._ligTopFile = pwobj.String(kwargs.get('ligTopFile', None))
    self._prolifFile = pwobj.String(kwargs.get('prolifFp', None))

  def __str__(self):
    return '{} ({}, hasTrj={})'.format(self.getClassName(), os.path.basename(self.getSystemFile()),
                                       self.hasTrajectory())

  def getSystemFile(self):
    return self.getFileName()

  def setSystemFile(self, value):
    self.setFileName(value)

  def getTopologyFile(self):
    return self._topoFile.get()

  def setTopologyFile(self, value):
    self._topoFile.set(value)

  def getLigandID(self):
    return self._ligName.get()

  def setLigandID(self, value):
    self._ligName.set(value)

  def hasTopology(self):
    if self.getTopologyFile():
      return True
    else:
      return False

  def hasTrajectory(self):
    if self.getTrajectoryFile():
      return True
    else:
      return False

  def hasLig(self):
    if self.getLigTopologyFile():
      return True
    else:
      return False

  def getTrajectoryFile(self):
    return self._trjFile.get()

  def setTrajectoryFile(self, value):
    value = os.path.relpath(value)
    self._trjFile.set(value)

  def getMinimizedFile(self):
    return self._minFile.get()

  def setMinimizedFile(self, value):
    value = os.path.relpath(value)
    self._minFile.set(value)

  def getForceField(self):
    return self._ff.get()

  def setForceField(self, value):
    self._ff.set(value)

  def getWaterForceField(self):
    return self._wff.get()

  def setWaterForceField(self, value):
    self._wff.set(value)

  def getSystemName(self):
    return getBaseName(self.getSystemFile())

  def getLigTopologyFile(self):
    return self._ligTopFile.get()

  def setLigTopologyFile(self, value):
    self._ligTopFile.set(value)

  def getProlifFile(self):
    return self._prolifFile.get()

  def setProlifFile(self, value):
    self._prolifFile.set(value)

class PharmFeature(data.EMObject):
  """ Represent a pharmacophore feature """

  def __init__(self, **kwargs):
    super().__init__(**kwargs)
    self._type = String(kwargs.get('type', None))
    self._X, self._Y, self._Z = Float(kwargs.get('x', None)), Float(kwargs.get('y', None)), \
                                Float(kwargs.get('z', None))
    self._radius = Float(kwargs.get('radius', 1.0))

  def __str__(self):
    s = '{} {} (Type: {}. Coords: ({:.2f}, {:.2f}, {:.2f}). Radius: {:.2f})'. \
      format(self.getClassName(), self.getObjId(), self.getType(), *self.getCoords(), self.getRadius())
    return s

  def getType(self):
    return self._type.get()

  def setType(self, value):
    self._type.set(value)

  def getRadius(self):
    return self._radius.get()

  def setRadius(self, value):
    self._radius.set(value)

  def getCoords(self):
    return self._X.get(), self._Y.get(), self._Z.get()

  def setCoords(self, values):
    self._X.set(values[0]), self._Y.set(values[1]), self._Z.set(values[2])

  def feat2Dic(self):
    return {'type': self.getType(), 'coords': self.getCoords(), 'radius': self.getRadius()}

  def setFeatFromDic(self, featDic):
    if 'type' in featDic:
      self.setType(featDic['type'])
    else:
      print('Type for {} has not been specified'.format(self))

    if 'coords' in featDic:
      self.setCoords(featDic['coords'])
    else:
      print('Coordinates for {} has not been specified'.format(self))

    if 'radius' in featDic:
      self.setRadius(featDic['radius'])
    else:
      self.setRadius(1.0)


class PharmacophoreChem(data.EMSet):
  """ Pharmacophore (built as a set of PharmFeature) """
  ITEM_TYPE = PharmFeature

  def __init__(self, **kwargs):
    data.EMSet.__init__(self, **kwargs)
    self._proteinFile = pwobj.String(kwargs.get('proteinFile', None))

  def __str__(self):
    s = '{} ({} features)'.format(self.getClassName(), self.getSize())
    return s

  def clone(self):
    clone = self.getClass()()
    clone.copy(self)
    clone.copyInfo(self)
    return clone

  def copyInfo(self, other):
    self._proteinFile = other._proteinFile

  def getSetPath(self):
    return os.path.abspath(self._mapperPath[0])

  def getSetDir(self, path=''):
    return os.path.join('/'.join(self.getSetPath().split('/')[:-1]), path)

  def setProteinFile(self, value):
    self._proteinFile.set(value)

  def getProteinFile(self):
    return self._proteinFile.get()

  def pharm2Dic(self):
    pDic = {}
    for feat in self:
      pDic[feat.getObjId()] = feat.feat2Dic()
    return pDic

  def setPharmFromDic(self, pDic):
    for featId in pDic:
      feat = PharmFeature().setFeatFromDic(pDic[featId])
      feat.setObjId(featId)
      self.append(feat)

class FastqFile(data.EMFile):
  """Object representing a FASTQ dataset."""

  def __init__(self, filename=None, **kwargs):
    kwargs.setdefault('format', 'FASTQ')
    kwargs.setdefault('hasQuality', True)
    kwargs.setdefault('isCompressed', False)

    super().__init__(filename=filename, **kwargs)

    self._format = pwobj.String(kwargs.get('format', 'FASTQ'))
    self._hasQuality = pwobj.Boolean(kwargs.get('hasQuality', True))
    self._isCompressed = pwobj.Boolean(kwargs.get('isCompressed', False))

    self._filename2 = pwobj.String(kwargs.get('filename2', None))
    self._sampleName = pwobj.String(kwargs.get('sampleName', None))
    self._isPaired = pwobj.Boolean(kwargs.get('isPaired', False))

    self._readLength = pwobj.Integer(kwargs.get('readLength', 0))
    self._numReads = pwobj.Integer(kwargs.get('numReads', 0))

    self._fastqcHtml = pwobj.String(kwargs.get('fastqcHtml', None))
    self._fastqcHtmlR1 = pwobj.String(kwargs.get('fastqcHtmlR1', None))
    self._fastqcHtmlR2 = pwobj.String(kwargs.get('fastqcHtmlR2', None))

    self._fastpHtml = pwobj.String(kwargs.get('fastpHtml', None))
    self._fastpJson = pwobj.String(kwargs.get('fastpJson', None))

  # -------------------------------------------------------
  # Format / quality / compression
  # -------------------------------------------------------

  def getFormat(self):
    return self._format.get()

  def setFormat(self, value):
    self._format.set(value)

  def hasQuality(self):
    return self._hasQuality.get()

  def setHasQuality(self, value):
    self._hasQuality.set(value)

  def isCompressed(self):
    return self._isCompressed.get()

  def setIsCompressed(self, value):
    self._isCompressed.set(value)

  # -------------------------------------------------------
  # Input files
  # -------------------------------------------------------

  def getFileName2(self):
    return self._filename2.get()

  def setFileName2(self, value):
    self._filename2.set(value)

  def hasFileName2(self):
    return bool(self.getFileName2())

  # -------------------------------------------------------
  # Sample information
  # -------------------------------------------------------

  def getSampleName(self):
    return self._sampleName.get()

  def setSampleName(self, value):
    self._sampleName.set(value)

  def isPaired(self):
    return self._isPaired.get()

  def setIsPaired(self, value):
    self._isPaired.set(value)

  # -------------------------------------------------------
  # FASTQ statistics
  # -------------------------------------------------------

  def getReadLength(self):
    return self._readLength.get()

  def setReadLength(self, value):
    self._readLength.set(value)

  def getNumReads(self):
    return self._numReads.get()

  def setNumReads(self, value):
    self._numReads.set(value)

  # -------------------------------------------------------
  # Capabilities
  # -------------------------------------------------------

  def supportsFastQC(self):
    return self.getFormat() == 'FASTQ' and self.hasQuality()

  # -------------------------------------------------------
  # Files
  # -------------------------------------------------------

  def getFiles(self):
    files = [self.getFileName()]

    if self.isPaired() and self.hasFileName2():
      files.append(self.getFileName2())

    files.extend(self.getHtmlFiles())
    files.append(self.getFastpJson())
    return list(dict.fromkeys(fn for fn in files if fn))

  # -------------------------------------------------------
  # FastQC
  # -------------------------------------------------------

  def getFastqcHtml(self):
    return self._fastqcHtml.get()

  def setFastqcHtml(self, value):
    self._fastqcHtml.set(value)

  def getFastqcHtmlR1(self):
    return self._fastqcHtmlR1.get()

  def setFastqcHtmlR1(self, value):
    self._fastqcHtmlR1.set(value)

  def getFastqcHtmlR2(self):
    return self._fastqcHtmlR2.get()

  def setFastqcHtmlR2(self, value):
    self._fastqcHtmlR2.set(value)

  def hasFastqcHtml(self):
    return bool(self.getFastqcHtml())

  def hasFastqcHtmlR1(self):
    return bool(self.getFastqcHtmlR1())

  def hasFastqcHtmlR2(self):
    return bool(self.getFastqcHtmlR2())

  def getFastqcFiles(self):
    return [fn for fn in [
      self.getFastqcHtml(),
      self.getFastqcHtmlR1(),
      self.getFastqcHtmlR2()
    ] if fn]

  # -------------------------------------------------------
  # fastp
  # -------------------------------------------------------

  def getFastpHtml(self):
    return self._fastpHtml.get()

  def setFastpHtml(self, value):
    self._fastpHtml.set(value)

  def hasFastpHtml(self):
    return bool(self.getFastpHtml())

  def getFastpJson(self):
    return self._fastpJson.get()

  def setFastpJson(self, value):
    self._fastpJson.set(value)

  def hasFastpJson(self):
    return bool(self.getFastpJson())

  # -------------------------------------------------------
  # HTML reports
  # -------------------------------------------------------

  def getHtmlFiles(self):
    htmlFiles = []

    if self.hasFastpHtml():
      htmlFiles.append(self.getFastpHtml())

    htmlFiles.extend(self.getFastqcFiles())

    return list(dict.fromkeys(htmlFiles))

  # -------------------------------------------------------
  # Representation
  # -------------------------------------------------------

  def __str__(self):
    sample = self.getSampleName() or 'unnamed'

    return '{} ({}, paired={}, compressed={}, reads={}, readLength={})'.format(
      self.getClassName(),
      sample,
      self.isPaired(),
      self.isCompressed(),
      self.getNumReads(),
      self.getReadLength()
    )

  def getObjLabel(self):
    sample = self.getSampleName()

    if sample:
      return sample

    fn = self.getFileName()
    return os.path.basename(fn) if fn else 'fastq'


class AlignmentFile(data.EMFile):
  """Object representing a SAM/BAM/CRAM alignment file."""

  def __init__(self, filename=None, **kwargs):
    super().__init__(filename=filename, **kwargs)

    self._format = pwobj.String(kwargs.get('format', 'BAM'))
    self._sampleName = pwobj.String(kwargs.get('sampleName', None))
    self._aligner = pwobj.String(kwargs.get('aligner', None))

    self._referenceFasta = pwobj.String(kwargs.get('referenceFasta', None))
    self._referenceGtf = pwobj.String(kwargs.get('referenceGtf', None))
    self._referenceName = pwobj.String(kwargs.get('referenceName', None))
    self._referenceSource = pwobj.String(kwargs.get('referenceSource', None))
    self._referenceScientificName = pwobj.String(kwargs.get('referenceScientificName', None))
    self._referenceAssembly = pwobj.String(kwargs.get('referenceAssembly', None))

    self._isSorted = pwobj.Boolean(kwargs.get('isSorted', False))
    self._isIndexed = pwobj.Boolean(kwargs.get('isIndexed', False))

    self._totalReads = pwobj.Integer(kwargs.get('totalReads', 0))
    self._mappedReads = pwobj.Integer(kwargs.get('mappedReads', 0))
    self._uniquelyMappedReads = pwobj.Integer(kwargs.get('uniquelyMappedReads', 0))
    self._multiMappedReads = pwobj.Integer(kwargs.get('multiMappedReads', 0))
    self._unmappedReads = pwobj.Integer(kwargs.get('unmappedReads', 0))

    self._mappingRate = pwobj.Float(kwargs.get('mappingRate', 0.0))
    self._uniqueMappingRate = pwobj.Float(kwargs.get('uniqueMappingRate', 0.0))
    self._multiMappingRate = pwobj.Float(kwargs.get('multiMappingRate', 0.0))
    self._unmappedRate = pwobj.Float(kwargs.get('unmappedRate', 0.0))

    self._indexFile = pwobj.String(kwargs.get('indexFile', None))
    self._logFile = pwobj.String(kwargs.get('logFile', None))
    self._command = pwobj.String(kwargs.get('command', None))

  # Format
  def getFormat(self):
    return self._format.get()

  def setFormat(self, value):
    self._format.set(value)

  def hasFormat(self):
    return bool(self.getFormat())

  # Sample
  def getSampleName(self):
    return self._sampleName.get()

  def setSampleName(self, value):
    self._sampleName.set(value)

  def hasSampleName(self):
    return bool(self.getSampleName())

  # Aligner
  def getAligner(self):
    return self._aligner.get()

  def setAligner(self, value):
    self._aligner.set(value)

  def hasAligner(self):
    return bool(self.getAligner())

  # Reference
  def getReferenceFasta(self):
    return self._referenceFasta.get()

  def setReferenceFasta(self, value):
    self._referenceFasta.set(value)

  def hasReferenceFasta(self):
    return bool(self.getReferenceFasta())

  def getReferenceGtf(self):
    return self._referenceGtf.get()

  def setReferenceGtf(self, value):
    self._referenceGtf.set(value)

  def hasReferenceGtf(self):
    return bool(self.getReferenceGtf())

  def getReferenceName(self):
    return self._referenceName.get()

  def setReferenceName(self, value):
    self._referenceName.set(value)

  def hasReferenceName(self):
    return bool(self.getReferenceName())

  def getReferenceSource(self):
    return self._referenceSource.get()

  def setReferenceSource(self, value):
    self._referenceSource.set(value)

  def hasReferenceSource(self):
    return bool(self.getReferenceSource())

  def getReferenceScientificName(self):
    return self._referenceScientificName.get()

  def setReferenceScientificName(self, value):
    self._referenceScientificName.set(value)

  def getReferenceAssembly(self):
    return self._referenceAssembly.get()

  def setReferenceAssembly(self, value):
    self._referenceAssembly.set(value)

  # Status
  def isSorted(self):
    return self._isSorted.get()

  def setIsSorted(self, value):
    self._isSorted.set(value)

  def isIndexed(self):
    return self._isIndexed.get()

  def setIsIndexed(self, value):
    self._isIndexed.set(value)

  # Statistics
  def getTotalReads(self):
    return self._totalReads.get()

  def setTotalReads(self, value):
    self._totalReads.set(value)

  def hasTotalReads(self):
    return (self.getTotalReads() or 0) > 0

  def getMappedReads(self):
    return self._mappedReads.get()

  def setMappedReads(self, value):
    self._mappedReads.set(value)

  def hasMappedReads(self):
    return (self.getMappedReads() or 0) > 0

  def getUniquelyMappedReads(self):
    return self._uniquelyMappedReads.get()

  def setUniquelyMappedReads(self, value):
    self._uniquelyMappedReads.set(value)

  def hasUniquelyMappedReads(self):
    return (self.getUniquelyMappedReads() or 0) > 0

  def getMultiMappedReads(self):
    return self._multiMappedReads.get()

  def setMultiMappedReads(self, value):
    self._multiMappedReads.set(value)

  def hasMultiMappedReads(self):
    return (self.getMultiMappedReads() or 0) > 0

  def getUnmappedReads(self):
    return self._unmappedReads.get()

  def setUnmappedReads(self, value):
    self._unmappedReads.set(value)

  def hasUnmappedReads(self):
    return (self.getUnmappedReads() or 0) > 0

  def getMappingRate(self):
    return self._mappingRate.get()

  def setMappingRate(self, value):
    self._mappingRate.set(value)

  def hasMappingRate(self):
    return (self.getMappingRate() or 0) > 0

  def getUniqueMappingRate(self):
    return self._uniqueMappingRate.get()

  def setUniqueMappingRate(self, value):
    self._uniqueMappingRate.set(value)

  def hasUniqueMappingRate(self):
    return (self.getUniqueMappingRate() or 0) > 0

  def getMultiMappingRate(self):
    return self._multiMappingRate.get()

  def setMultiMappingRate(self, value):
    self._multiMappingRate.set(value)

  def hasMultiMappingRate(self):
    return (self.getMultiMappingRate() or 0) > 0

  def getUnmappedRate(self):
    return self._unmappedRate.get()

  def setUnmappedRate(self, value):
    self._unmappedRate.set(value)

  def hasUnmappedRate(self):
    return (self.getUnmappedRate() or 0) > 0

  # Files
  def getIndexFile(self):
    return self._indexFile.get()

  def setIndexFile(self, value):
    self._indexFile.set(value)

  def hasIndexFile(self):
    return bool(self.getIndexFile())

  def getLogFile(self):
    return self._logFile.get()

  def setLogFile(self, value):
    self._logFile.set(value)

  def hasLogFile(self):
    return bool(self.getLogFile())

  def getIndexName(self):
    return os.path.basename(self.getIndexFile()) if self.hasIndexFile() else None

  def getLogName(self):
    return os.path.basename(self.getLogFile()) if self.hasLogFile() else None

  # Command
  def getCommand(self):
    return self._command.get()

  def setCommand(self, value):
    self._command.set(value)

  def hasCommand(self):
    return bool(self.getCommand())

  def isComplete(self):
    filename = self.getFileName()
    if not filename or not os.path.isfile(filename) or os.path.getsize(filename) == 0:
      return False
    if (self.getFormat() or '').upper() in ('BAM', 'CRAM'):
      index = self.getIndexFile()
      return bool(index and os.path.isfile(index) and os.path.getsize(index) > 0)
    return True

  def getStatistics(self):
    return {
      'totalReads': self.getTotalReads(),
      'mappedReads': self.getMappedReads(),
      'uniquelyMappedReads': self.getUniquelyMappedReads(),
      'multiMappedReads': self.getMultiMappedReads(),
      'unmappedReads': self.getUnmappedReads(),
      'mappingRate': self.getMappingRate(),
      'uniqueMappingRate': self.getUniqueMappingRate(),
      'multiMappingRate': self.getMultiMappingRate(),
      'unmappedRate': self.getUnmappedRate()
    }

  def getFiles(self):
    files = []

    if self.getFileName():
      files.append(self.getFileName())

    if self.hasIndexFile():
      files.append(self.getIndexFile())

    if self.hasLogFile():
      files.append(self.getLogFile())

    files.extend([self.getReferenceFasta(), self.getReferenceGtf()])
    return list(dict.fromkeys(path for path in files if path))

  def getSummary(self):
    return {
      'Total reads': self.getTotalReads(),
      'Mapped reads': self.getMappedReads(),
      'Mapping rate (%)': self.getMappingRate(),
      'Uniquely mapped reads': self.getUniquelyMappedReads(),
      'Unique mapping rate (%)': self.getUniqueMappingRate(),
      'Multi-mapped reads': self.getMultiMappedReads(),
      'Multi-mapping rate (%)': self.getMultiMappingRate(),
      'Unmapped reads': self.getUnmappedReads(),
      'Unmapped rate (%)': self.getUnmappedRate()
    }

  def __str__(self):
    sample = self.getSampleName() or 'unnamed'
    mappingRate = self.getMappingRate()
    details = [sample, self.getFormat()]
    if mappingRate is not None:
      details.append('{:.2f}% mapped'.format(mappingRate))
    return '{} ({})'.format(self.getClassName(), ', '.join(str(d) for d in details if d))

  def getObjLabel(self):
    if self.hasSampleName():
      return self.getSampleName()
    fn = self.getFileName()
    if fn:
      return os.path.basename(fn)
    return '{} alignment'.format(self.getFormat().lower())


class Genome(data.EMObject):
  """Object representing a reference genome."""

  def __init__(self, **kwargs):
    super().__init__(**kwargs)

    self._scientificName = pwobj.String(kwargs.get('scientificName', None))
    self._assembly = pwobj.String(kwargs.get('assembly', None))
    self._source = pwobj.String(kwargs.get('source', None))
    self._release = pwobj.String(kwargs.get('release', None))
    self._ensemblSpecies = pwobj.String(kwargs.get('ensemblSpecies', None))
    self._collection = pwobj.String(kwargs.get('collection', None))
    self._assemblyAccession = pwobj.String(kwargs.get('assemblyAccession', None))
    self._annotationRelease = pwobj.String(kwargs.get('annotationRelease', None))
    self._taxonomyId = pwobj.String(kwargs.get('taxonomyId', None))
    self._fastaUrl = pwobj.String(kwargs.get('fastaUrl', None))
    self._gtfUrl = pwobj.String(kwargs.get('gtfUrl', None))
    self._fastaChecksum = pwobj.String(kwargs.get('fastaChecksum', None))
    self._gtfChecksum = pwobj.String(kwargs.get('gtfChecksum', None))
    self._downloadDate = pwobj.String(kwargs.get('downloadDate', None))
    self._sequenceCount = pwobj.Integer(kwargs.get('sequenceCount', None))
    self._genomeLength = pwobj.Integer(kwargs.get('genomeLength', None))
    self._annotationStatus = pwobj.String(kwargs.get('annotationStatus', None))
    self._validationStatus = pwobj.String(kwargs.get('validationStatus', None))

    self._fastaFile = pwobj.String(kwargs.get('fastaFile', None))
    self._gtfFile = pwobj.String(kwargs.get('gtfFile', None))


  # -------------------------------------------------------
  # Genome information
  # -------------------------------------------------------

  def getScientificName(self):
    return self._scientificName.get()

  def setScientificName(self, value):
    self._scientificName.set(value)

  def hasScientificName(self):
    return bool(self.getScientificName())

  def getAssembly(self):
    return self._assembly.get()

  def setAssembly(self, value):
    self._assembly.set(value)

  def hasAssembly(self):
    return bool(self.getAssembly())

  def getSource(self):
    return self._source.get()

  def setSource(self, value):
    self._source.set(value)

  def hasSource(self):
    return bool(self.getSource())

  def getRelease(self):
    return self._release.get()

  def setRelease(self, value):
    self._release.set(value)

  def hasRelease(self):
    return bool(self.getRelease())

  def getEnsemblSpecies(self):
    return self._ensemblSpecies.get()

  def setEnsemblSpecies(self, value):
    self._ensemblSpecies.set(value)

  def hasEnsemblSpecies(self):
    return bool(self.getEnsemblSpecies())

  def getCollection(self): return self._collection.get()
  def setCollection(self, value): self._collection.set(value)
  def getAssemblyAccession(self): return self._assemblyAccession.get()
  def setAssemblyAccession(self, value): self._assemblyAccession.set(value)
  def getAnnotationRelease(self): return self._annotationRelease.get()
  def setAnnotationRelease(self, value): self._annotationRelease.set(value)
  def getTaxonomyId(self): return self._taxonomyId.get()
  def setTaxonomyId(self, value): self._taxonomyId.set(value)
  def getFastaUrl(self): return self._fastaUrl.get()
  def setFastaUrl(self, value): self._fastaUrl.set(value)
  def getGtfUrl(self): return self._gtfUrl.get()
  def setGtfUrl(self, value): self._gtfUrl.set(value)
  def getFastaChecksum(self): return self._fastaChecksum.get()
  def setFastaChecksum(self, value): self._fastaChecksum.set(value)
  def getGtfChecksum(self): return self._gtfChecksum.get()
  def setGtfChecksum(self, value): self._gtfChecksum.set(value)
  def getDownloadDate(self): return self._downloadDate.get()
  def setDownloadDate(self, value): self._downloadDate.set(value)
  def getSequenceCount(self): return self._sequenceCount.get()
  def setSequenceCount(self, value): self._sequenceCount.set(value)
  def getGenomeLength(self): return self._genomeLength.get()
  def setGenomeLength(self, value): self._genomeLength.set(value)
  def getAnnotationStatus(self): return self._annotationStatus.get()
  def setAnnotationStatus(self, value): self._annotationStatus.set(value)
  def getValidationStatus(self): return self._validationStatus.get()
  def setValidationStatus(self, value): self._validationStatus.set(value)

  # -------------------------------------------------------
  # Reference files
  # -------------------------------------------------------

  def getFastaFile(self):
    return self._fastaFile.get()

  def setFastaFile(self, value):
    self._fastaFile.set(value)

  def hasFastaFile(self):
    return bool(self.getFastaFile())

  def getFastaName(self):
    if self.hasFastaFile():
      return os.path.basename(self.getFastaFile())
    return None

  def getGtfFile(self):
    return self._gtfFile.get()

  def setGtfFile(self, value):
    self._gtfFile.set(value)

  def hasGtfFile(self):
    return bool(self.getGtfFile())

  def getGtfName(self):
    if self.hasGtfFile():
      return os.path.basename(self.getGtfFile())
    return None

  def getFiles(self):
    """Return the reference files associated with this genome."""
    return list(dict.fromkeys(path for path in (self.getFastaFile(), self.getGtfFile()) if path))

  # -------------------------------------------------------
  # Representation
  # -------------------------------------------------------

  def __str__(self):
    species = self.getScientificName() or "Unknown"
    assembly = self.getAssembly() or "Unknown"
    release = self.getRelease() or "Unknown"

    return "{} ({}, Ensembl {})".format(
      species,
      assembly,
      release
    )

  def getObjLabel(self):
    label = self.getScientificName() or "Genome"

    if self.hasAssembly():
      label += " ({})".format(self.getAssembly())

    return label


class SetOfGenomes(data.EMSet):
  """Set of genomes."""

  ITEM_TYPE = Genome
  FILE_TEMPLATE_NAME = "setOfGenomes%s.sqlite"

  def getGenomeById(self, genomeId):
    """Return the genome stored at the given position (1-based)."""
    for i, genome in enumerate(self, start=1):
      if i == genomeId:
        return genome
    return None

  def getGenomeLabels(self):
    """Return one label per genome."""
    labels = []

    for i, genome in enumerate(self, start=1):
      labels.append(
        "{} - {} ({})".format(
          i,
          genome.getScientificName() or "Unknown",
          genome.getAssembly() or "Unknown"
        )
      )

    return labels

class RNASeqExpression(data.EMFile):
  """Native Cufflinks/Cuffdiff expression tables and their analysis metadata.

  The primary file is isoforms.fpkm_tracking. Related paths keep the
  native output schema; condition labels are separate from sample names.
  """

  def __init__(self, filename=None, **kwargs):
    super().__init__(filename=filename, **kwargs)
    self._program = pwobj.String(kwargs.get('program', None))
    self._sampleName = pwobj.String(kwargs.get('sampleName', None))
    self._comparisonSample = pwobj.String(kwargs.get('comparisonSample', None))
    self._sampleLabel = pwobj.String(kwargs.get('sampleLabel', None))
    self._comparisonLabel = pwobj.String(kwargs.get('comparisonLabel', None))
    self._referenceGtf = pwobj.String(kwargs.get('referenceGtf', None))
    self._referenceFasta = pwobj.String(kwargs.get('referenceFasta', None))
    self._scientificName = pwobj.String(kwargs.get('scientificName', None))
    self._assembly = pwobj.String(kwargs.get('assembly', None))
    self._genesFile = pwobj.String(kwargs.get('genesFile', None))
    self._transcriptsFile = pwobj.String(kwargs.get('transcriptsFile', None))
    self._isoformDiffFile = pwobj.String(kwargs.get('isoformDiffFile', None))
    self._geneDiffFile = pwobj.String(kwargs.get('geneDiffFile', None))
    self._command = pwobj.String(kwargs.get('command', None))

  def getProgram(self):
    return self._program.get()

  def setProgram(self, value):
    self._program.set(value)

  def getSampleName(self):
    return self._sampleName.get()

  def setSampleName(self, value):
    self._sampleName.set(value)

  def getComparisonSample(self):
    return self._comparisonSample.get()

  def setComparisonSample(self, value):
    self._comparisonSample.set(value)

  def getSampleLabel(self):
    return self._sampleLabel.get()

  def setSampleLabel(self, value):
    self._sampleLabel.set(value)

  def getComparisonLabel(self):
    return self._comparisonLabel.get()

  def setComparisonLabel(self, value):
    self._comparisonLabel.set(value)

  def getSampleFpkmColumn(self):
    return '{}_FPKM'.format(self.getSampleLabel()) if self.getProgram() == 'cuffdiff' and self.getSampleLabel() else 'FPKM'

  def getComparisonFpkmColumn(self):
    return '{}_FPKM'.format(self.getComparisonLabel()) if self.getProgram() == 'cuffdiff' and self.getComparisonLabel() else None

  def getReferenceGtf(self):
    return self._referenceGtf.get()

  def setReferenceGtf(self, value):
    self._referenceGtf.set(value)

  def getReferenceFasta(self):
    return self._referenceFasta.get()

  def setReferenceFasta(self, value):
    self._referenceFasta.set(value)

  def getScientificName(self):
    return self._scientificName.get()

  def setScientificName(self, value):
    self._scientificName.set(value)

  def getAssembly(self):
    return self._assembly.get()

  def setAssembly(self, value):
    self._assembly.set(value)

  def getGenesFile(self):
    return self._genesFile.get()

  def setGenesFile(self, value):
    self._genesFile.set(value)

  def getTranscriptsFile(self):
    return self._transcriptsFile.get()

  def setTranscriptsFile(self, value):
    self._transcriptsFile.set(value)

  def getIsoformDiffFile(self):
    return self._isoformDiffFile.get()

  def setIsoformDiffFile(self, value):
    self._isoformDiffFile.set(value)

  def getGeneDiffFile(self):
    return self._geneDiffFile.get()

  def setGeneDiffFile(self, value):
    self._geneDiffFile.set(value)

  def getCommand(self):
    return self._command.get()

  def setCommand(self, value):
    self._command.set(value)

  def getOutputDirectory(self):
    return os.path.dirname(self.getFileName()) if self.getFileName() else None

  def getFiles(self):
    files = [self.getFileName(), self.getGenesFile(), self.getTranscriptsFile(),
             self.getIsoformDiffFile(), self.getGeneDiffFile(),
             self.getReferenceGtf(), self.getReferenceFasta()]
    return list(dict.fromkeys(path for path in files if path))

  def getObjLabel(self):
    label = self.getSampleLabel() or self.getSampleName() or 'Expression'
    if self.getComparisonLabel():
      label += ' vs ' + self.getComparisonLabel()
    return label

class VariantAnnotation(data.EMFile):
    """Native tabular VEP output with reference and command metadata."""

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self._scientificName = pwobj.String(kwargs.get('scientificName'))
        self._assembly = pwobj.String(kwargs.get('assembly'))
        self._cacheVersion = pwobj.Integer(kwargs.get('cacheVersion'))
        self._command = pwobj.String(kwargs.get('command'))
        self._sourceVcf = pwobj.String(kwargs.get('sourceVcf'))
        self._referenceFasta = pwobj.String(kwargs.get('referenceFasta'))
        self._statistics = pwobj.String(kwargs.get('statistics'))
        self._selection = pwobj.String(kwargs.get('selection'))
        self._referenceValidation = pwobj.String(kwargs.get('referenceValidation'))

    def getScientificName(self):
        return self._scientificName.get()

    def getAssembly(self):
        return self._assembly.get()

    def getCacheVersion(self):
        return self._cacheVersion.get()

    def getCommand(self):
        return self._command.get()

    def getSourceVcf(self): return self._sourceVcf.get()
    def getReferenceFasta(self): return self._referenceFasta.get()
    def getStatistics(self): return self._statistics.get()
    def setStatistics(self, value): self._statistics.set(value)
    def getSelection(self): return self._selection.get()
    def setSelection(self, value): self._selection.set(value)
    def getReferenceValidation(self): return self._referenceValidation.get()


class MutationReport(data.EMFile):
    """Candidate CSV, mutation/transcript TSV and WT/MUT peptide FASTA.

    The primary CSV retains seq,symbol,FPKM and unique mutant sequences,
    while the detailed TSV keeps all accepted transcript effects.

    Each row represents one annotated transcript effect; variants are not
    collapsed across proteins and separate variants are not phased together.
    Rejected effects are recorded separately with the reason.
    """

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self._peptidesFile = pwobj.String(kwargs.get('peptidesFile'))
        self._mutationsFile = pwobj.String(kwargs.get('mutationsFile'))
        self._peptideLength = pwobj.Integer(kwargs.get('peptideLength', 25))
        self._rejectedFile = pwobj.String(kwargs.get('rejectedFile'))
        self._scientificName = pwobj.String(kwargs.get('scientificName'))
        self._assembly = pwobj.String(kwargs.get('assembly'))
        self._flankSize = pwobj.Integer(kwargs.get('flankSize'))
        self._proteinFasta = pwobj.String(kwargs.get('proteinFasta'))
        self._expressionColumn = pwobj.String(kwargs.get('expressionColumn'))
        self._minimumFPKM = pwobj.Float(kwargs.get('minimumFPKM', 0))

    def getMutationsFile(self):
        return self._mutationsFile.get()

    def getPeptideLength(self):
        return self._peptideLength.get()

    def getPeptidesFile(self):
        return self._peptidesFile.get()

    def getRejectedFile(self):
        return self._rejectedFile.get()

    def getScientificName(self):
        return self._scientificName.get()

    def getAssembly(self):
        return self._assembly.get()

    def getFlankSize(self):
        return self._flankSize.get()

    def getProteinFasta(self):
        return self._proteinFasta.get()

    def getExpressionColumn(self):
        return self._expressionColumn.get()

    def getMinimumFPKM(self):
        return self._minimumFPKM.get()

    def getFiles(self):
        return [path for path in (self.getFileName(), self.getPeptidesFile(),
                                 self.getRejectedFile(), self.getProteinFasta(), self.getMutationsFile()) if path]


class FusionReport(data.EMFile):
    """Gene fusions and other transcript rearrangements called by Arriba.

    The main file is the Arriba fusions.tsv (fusions passing all filters).
    Related files keep the discarded candidates, the fusion junction
    peptides (CSV and FASTA, one row per unique peptide), the fusions
    without a usable peptide with the reason, and the fusions as a VCF.
    """

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self._discardedFile = pwobj.String(kwargs.get('discardedFile'))
        self._peptidesFile = pwobj.String(kwargs.get('peptidesFile'))
        self._peptidesFasta = pwobj.String(kwargs.get('peptidesFasta'))
        self._rejectedFile = pwobj.String(kwargs.get('rejectedFile'))
        self._vcfFile = pwobj.String(kwargs.get('vcfFile'))
        self._sampleName = pwobj.String(kwargs.get('sampleName'))
        self._scientificName = pwobj.String(kwargs.get('scientificName'))
        self._assembly = pwobj.String(kwargs.get('assembly'))
        self._referenceFasta = pwobj.String(kwargs.get('referenceFasta'))
        self._peptideLength = pwobj.Integer(kwargs.get('peptideLength', 25))
        self._minConfidence = pwobj.String(kwargs.get('minConfidence'))
        self._numFusions = pwobj.Integer(kwargs.get('numFusions', 0))
        self._numPeptides = pwobj.Integer(kwargs.get('numPeptides', 0))

    def getDiscardedFile(self):
        return self._discardedFile.get()

    def getPeptidesFile(self):
        return self._peptidesFile.get()

    def getPeptidesFasta(self):
        return self._peptidesFasta.get()

    def getRejectedFile(self):
        return self._rejectedFile.get()

    def getVcfFile(self):
        return self._vcfFile.get()

    def getSampleName(self):
        return self._sampleName.get()

    def getScientificName(self):
        return self._scientificName.get()

    def getAssembly(self):
        return self._assembly.get()

    def getReferenceFasta(self):
        return self._referenceFasta.get()

    def getPeptideLength(self):
        return self._peptideLength.get()

    def getMinConfidence(self):
        return self._minConfidence.get()

    def getNumFusions(self):
        return self._numFusions.get()

    def getNumPeptides(self):
        return self._numPeptides.get()

    def getFiles(self):
        return [path for path in (self.getFileName(), self.getDiscardedFile(), self.getPeptidesFile(),
                                 self.getPeptidesFasta(), self.getRejectedFile(), self.getVcfFile()) if path]

    def __str__(self):
        return '{} ({} fusions, {} peptides)'.format(
            self.getClassName(), self.getNumFusions(), self.getNumPeptides())


class VCFFile(data.EMFile):
    """Object representing a Variant Call Format (VCF) file."""

    def __init__(self, filename=None, **kwargs):
      super().__init__(filename=filename, **kwargs)

      self._scientificName = pwobj.String(
        kwargs.get('scientificName', None)
      )
      self._assembly = pwobj.String(
        kwargs.get('assembly', None)
      )
      self._source = pwobj.String(
        kwargs.get('source', None)
      )
      self._database = pwobj.String(
        kwargs.get('database', None)
      )
      self._release = pwobj.String(
        kwargs.get('release', None)
      )
      self._variantType = pwobj.String(
        kwargs.get('variantType', None)
      )
      self._indexFile = pwobj.String(
        kwargs.get('indexFile', None)
      )
      self._isCompressed = pwobj.Boolean(
        kwargs.get('isCompressed', False)
      )
      self._referenceFasta = pwobj.String(kwargs.get('referenceFasta', None))
      self._tumorSample = pwobj.String(kwargs.get('tumorSample', None))
      self._normalSample = pwobj.String(kwargs.get('normalSample', None))
      self._filteringApplied = pwobj.Boolean(kwargs.get('filteringApplied', False))
      self._resourceType = pwobj.String(kwargs.get('resourceType', None))
      self._indexOrigin = pwobj.String(kwargs.get('indexOrigin', None))
      self._validationStatus = pwobj.String(kwargs.get('validationStatus', None))
      self._vcfVersion = pwobj.String(kwargs.get('vcfVersion', None))
      self._sampleNames = pwobj.String(kwargs.get('sampleNames', None))

    def getResourceType(self): return self._resourceType.get()
    def setResourceType(self, value): self._resourceType.set(value)
    def getIndexOrigin(self): return self._indexOrigin.get()
    def setIndexOrigin(self, value): self._indexOrigin.set(value)
    def getValidationStatus(self): return self._validationStatus.get()
    def setValidationStatus(self, value): self._validationStatus.set(value)
    def getVcfVersion(self): return self._vcfVersion.get()
    def setVcfVersion(self, value): self._vcfVersion.set(value)
    def getSampleNames(self): return self._sampleNames.get()
    def setSampleNames(self, value): self._sampleNames.set(value)

    # -------------------------------------------------------
    # Species
    # -------------------------------------------------------

    def getScientificName(self):
      return self._scientificName.get()

    def setScientificName(self, value):
      self._scientificName.set(value)

    def hasScientificName(self):
      return bool(self.getScientificName())

    # -------------------------------------------------------
    # Assembly
    # -------------------------------------------------------

    def getAssembly(self):
      return self._assembly.get()

    def setAssembly(self, value):
      self._assembly.set(value)

    def hasAssembly(self):
      return bool(self.getAssembly())

    # -------------------------------------------------------
    # Source
    # -------------------------------------------------------

    def getSource(self):
      return self._source.get()

    def setSource(self, value):
      self._source.set(value)

    def hasSource(self):
      return bool(self.getSource())

    # -------------------------------------------------------
    # Database
    # -------------------------------------------------------

    def getDatabase(self):
      return self._database.get()

    def setDatabase(self, value):
      self._database.set(value)

    def hasDatabase(self):
      return bool(self.getDatabase())

    # -------------------------------------------------------
    # Release
    # -------------------------------------------------------

    def getRelease(self):
      return self._release.get()

    def setRelease(self, value):
      self._release.set(value)

    def hasRelease(self):
      return bool(self.getRelease())

    # -------------------------------------------------------
    # Variant type
    # -------------------------------------------------------

    def getVariantType(self):
      return self._variantType.get()

    def setVariantType(self, value):
      self._variantType.set(value)

    def hasVariantType(self):
      return bool(self.getVariantType())

    # -------------------------------------------------------
    # Index
    # -------------------------------------------------------

    def getIndexFile(self):
      return self._indexFile.get()

    def setIndexFile(self, value):
      self._indexFile.set(value)

    def hasIndexFile(self):
      return bool(self.getIndexFile())

    # -------------------------------------------------------
    # Compression
    # -------------------------------------------------------

    def isCompressed(self):
      return self._isCompressed.get()

    def setIsCompressed(self, value):
      self._isCompressed.set(value)

    # -------------------------------------------------------
    # Calling metadata
    # -------------------------------------------------------

    def getReferenceFasta(self):
      return self._referenceFasta.get()

    def setReferenceFasta(self, value):
      self._referenceFasta.set(value)

    def getTumorSample(self):
      return self._tumorSample.get()

    def setTumorSample(self, value):
      self._tumorSample.set(value)

    def getNormalSample(self):
      return self._normalSample.get()

    def setNormalSample(self, value):
      self._normalSample.set(value)

    def getFilteringApplied(self):
      return self._filteringApplied.get()

    def setFilteringApplied(self, value):
      self._filteringApplied.set(value)

    # -------------------------------------------------------
    # Files
    # -------------------------------------------------------

    def getFiles(self):
      files = []

      if self.getFileName():
        files.append(self.getFileName())

      if self.hasIndexFile():
        files.append(self.getIndexFile())

      files.append(self.getReferenceFasta())
      return list(dict.fromkeys(path for path in files if path))

    # -------------------------------------------------------
    # Representation
    # -------------------------------------------------------

    def __str__(self):
      species = self.getScientificName() or 'Unknown'
      assembly = self.getAssembly() or 'Unknown'
      source = self.getSource() or 'Unknown'
      database = self.getDatabase() or 'Unknown'

      return '{} ({}, {}, {}, {})'.format(
        self.getClassName(),
        species,
        assembly,
        source,
        database
      )

    def getObjLabel(self):
      species = self.getScientificName()

      if species:
        if self.hasAssembly():
          return '{} ({})'.format(
            species,
            self.getAssembly()
          )

        return species

      filename = self.getFileName()

      if filename:
        return os.path.basename(filename)

      return 'VCF'

class SetOfVCFFiles(data.EMSet):
    """Set of VCF files."""

    ITEM_TYPE = VCFFile
    FILE_TEMPLATE_NAME = "setOfVCFFiles%s.sqlite"

    def getVCFById(self, vcfId):
      """Return the VCF stored at the given position (1-based)."""
      for i, vcfFile in enumerate(self, start=1):
        if i == vcfId:
          return vcfFile

      return None

    def getVCFLabels(self):
      """Return one label per VCF file."""
      labels = []

      for i, vcfFile in enumerate(self, start=1):
        labels.append(
          '{} - {} ({})'.format(
            i,
            vcfFile.getScientificName() or 'Unknown',
            vcfFile.getAssembly() or 'Unknown'
          )
        )

      return labels

############################################################
##############  POSSIBLE OUTPUTS OBJECTS ###################
############################################################

class PredictStructROIsOutput(enum.Enum):
  outputStructROIs = SetOfStructROIs
