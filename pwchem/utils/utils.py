# **************************************************************************
# *
# * Authors: Daniel Del Hoyo (ddelhoyo@cnb.csic.es)
# *          Carlos Oscar Sorzano (coss@cnb.csic.es)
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
import tempfile

# General imports
import os, shutil, json, requests, time, subprocess, sys, multiprocessing, re
import random as rd
import numpy as np
from Bio.PDB import PDBParser, MMCIFParser, PDBIO, Select, MMCIFIO
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

# Scipion em imports
from pwem.convert import AtomicStructHandler
from pwem.convert.atom_struct import toPdb, toCIF
from pwem.objects.data import Sequence, Object, String, Integer, Float, Pointer

# Plugin imports
from ..constants import PML_SURF_EACH, PML_SURF_STR, OPENBABEL_DIC, RDKIT_DIC, CIF_DEF_HEADER, CIF_DEF_COLS
from .. import Plugin as pwchemPlugin
from ..utils.scriptUtils import makeSubsets, performBatchThreading

confFirstLine = {'.pdb': 'REMARK', '.pdbqt': 'REMARK',
                 '.mol2': '@<TRIPOS>MOLECULE'}

RESIDUES3TO1 = {'CYS': 'C', 'ASP': 'D', 'SER': 'S', 'GLN': 'Q', 'LYS': 'K',
                'ILE': 'I', 'PRO': 'P', 'THR': 'T', 'PHE': 'F', 'ASN': 'N',
                'GLY': 'G', 'HIS': 'H', 'LEU': 'L', 'ARG': 'R', 'TRP': 'W',
                'ALA': 'A', 'VAL': 'V', 'GLU': 'E', 'TYR': 'Y', 'MET': 'M'}

RESIDUES1TO3 = {v: k for k, v in RESIDUES3TO1.items()}

MODIFIED_RESIDUES3TO1 = {'PTR': 'y', 'TPO': 'p', 'SEP': 's', 'HYP': 'h', 'TYS': 'z',
                         'MLZ': 'k', 'MLY': 'm', 'M3L': 'l', 'H1S': 'o', 'H2S': 'e',
                         'H3S': 'f', 'ALL': 'X', 'HZP': 'p', 'CYX': 'C', 'HID': 'H',
                         'HIE': 'H', 'MSE': 'M', 'ASH': 'D', 'GLH': 'E', 'LYN': 'K'}

SEED_RANDOM = '''get_seeded_random()
{
  seed="$1"
  openssl enc -aes-256-ctr -pass pass:"$seed" -nosalt \
    </dev/zero 2>/dev/null
}'''

def checkNormalResidues(sequence):
  return all([res in RESIDUES1TO3 for res in sequence])

def parseResidueIndexes(idxStr):
  """Parse a residue index string into the list of residue numbers it defines.
  Accepts single indexes, ranges and any comma-separated combination of them,
  so "12-18", "12,15,20" and "12-18,25" are all valid."""
  idxs = []
  for part in str(idxStr).split(','):
    lims = part.strip().split('-')
    idxs += list(range(int(lims[0]), int(lims[-1]) + 1))
  return idxs

def groupResidueIndexes(idxs):
  """Inverse of parseResidueIndexes: write a sorted list of residue numbers as the
  shortest equivalent string, collapsing consecutive runs into ranges."""
  groups = []
  for idx in sorted(set(idxs)):
    if groups and idx == groups[-1][-1] + 1:
      groups[-1].append(idx)
    else:
      groups.append([idx])
  return ','.join([str(g[0]) if len(g) == 1 else f'{g[0]}-{g[-1]}' for g in groups])

################# Generic function utils #####################
def insistentExecution(func, *args, maxTimes=5, sleepTime=0, verbose=False):
  """
  ### This function will try to run the given function, and if it fails,
  ### it will retry it the set number of times until it works or has done it the set number of times.

  #### Params:
  - func (function): Function to execute.
  - *args: Optional. Arguments passed to the given function.
  - maxTime (int): Optional. Max number or retries. Default: 5.
  - sleepTime (int): Optional. Number of seconds to wait between each attempt.

  #### Example:
  getUrlContent = lambda url: urlopen(url).read().decode('utf-8')
  content = insistentExecution(getUrlContent, url, maxTimes=10)
  """
  # Printing message if verbose mode is active
  if verbose:
    print("Attempting to run function. Retries left: ", maxTimes)
    sys.stdout.flush()
    
  # Attept to run the function
  try:
    return func(*args)
  except Exception as e:
    # Saving exception message
    exception = e
  
  # If function gets to this point, execution failed
  # Show message if verbose is set
  if verbose:
    print("Execution failed with message:\n", exception)
  # Check current number of retries
  if maxTimes > 1:
    if verbose:
      print("Retrying...")
      sys.stdout.flush()
    # If there is at least one retry left, call function again with one less retry
    if sleepTime > 0:
      # Sleep sleepTime seconds if it is greater than 0 seconds
      time.sleep(sleepTime)
    return insistentExecution(func, *args, maxTimes=maxTimes-1, sleepTime=sleepTime, verbose=verbose)
  else:
    if verbose:
      print("All executions failed. Re-raising exception.")
      sys.stdout.flush()
    # If max number of retries was fulfilled, raise exception
    raise exception

def reduceNRandomLines(inFile, n, oDir='/tmp', seed=None):
  tFile = os.path.abspath(os.path.join(oDir, 'temp.txt'))
  precall = '' if seed is None else f'{SEED_RANDOM} && '
  randomArg = '' if seed is None else f' --random-source=<(get_seeded_random {seed}) '
  command = f'{precall}shuf -n {n} {os.path.abspath(inFile)}{randomArg}> {tFile}'
  subprocess.check_call(['bash', '-c', command])
  os.rename(tFile, inFile)

def gunzipFile(gzFile, oFile=None, remove=False):
  if oFile is None:
    filename = '.'.join(getBaseFileName(gzFile).split('.')[:-1])
    oFile = os.path.join(os.path.dirname(gzFile), filename)

  subprocess.check_call(f'gunzip -d {gzFile} -c > {oFile}', shell=True)
  if remove:
    os.remove(gzFile)
  return oFile

def swapColumns(smiFile, swaps=(1,2), oDir='/tmp'):
  smiFile = os.path.abspath(smiFile)
  tFile = os.path.abspath(os.path.join(oDir, 'smis.smi'))
  subprocess.check_call(f"awk '{{ t=${swaps[0]}; ${swaps[0]}=${swaps[1]}; ${swaps[1]}=t; print }}' "
                        f"{smiFile} > {tFile}", shell=True)
  os.rename(tFile, smiFile)

def concatFiles(inFiles, oFile, remove=False, skipHead=0):
  subprocess.check_call(f'awk FNR!={skipHead} {" ".join(inFiles)} > {oFile}', shell=True)
  if remove:
    [os.remove(file) for file in inFiles]

def concatGZFiles(inFiles, oFile, remove):
  cmd = f'zcat {" ".join(inFiles)} > {oFile}'
  subprocess.check_call(cmd, shell=True)
  if remove:
    [os.remove(file) for file in inFiles]

def mergeFiles(inFiles, outFile=None, oDir='', sep='', remove=False):
  inTexts = []
  for inFile in inFiles:
    with open(inFile) as f:
      inTexts.append(f.read())

  outFile = os.path.join(oDir, f'mergedFiles{os.path.splitext(inFile)[-1]}') if outFile is None else outFile
  with open(outFile, 'w') as fo:
    fo.write(sep.join(inTexts))

  if remove:
    [os.remove(inFile) for inFile in inFiles]
  return outFile

def findThreadFiles(filename, directory=None):
  '''Finds the thread files (file_i.txt) in a directory.
  filename: name of the merged file (file.txt)
  directory: directory where the thread files are. If None, will expect filename to be a path
  '''
  if not directory:
    directory, filename = os.path.dirname(filename), os.path.split(filename)[-1]

  basename, ext = os.path.splitext(getBaseFileName(filename))
  pattern = re.compile(rf"{basename}_\d+{ext}")

  matchingFiles = [os.path.join(directory, f) for f in os.listdir(directory) if pattern.match(f)]
  return matchingFiles

def concatThreadFiles(concatFile, inDir=None, remove=True):
  thFiles = findThreadFiles(concatFile, directory=inDir)
  concatFiles(thFiles, concatFile, remove=remove)

def removeThreadDirectories(pattern, inDir=None):
  '''Remove the set of thread directories: pattern_id'''
  if inDir is None:
    inDir = os.path.dirname(pattern)
  inDir = os.path.abspath(inDir)
  basePatern = os.path.basename(pattern)

  for file in os.listdir(inDir):
    if basePatern in file:
      shutil.rmtree(os.path.join(inDir, file))


def organizeThreads(nTasks, nThreads):
  if nTasks > nThreads:
    return [1] * nTasks
  else:
    subsets = [0 for _ in range(nTasks)]
    for i in range(nThreads):
      subsets[i % nTasks] += 1
  return subsets

def insistentRun(protocol, programPath, progArgs, envDic=None, nMax=5, sleepTime=1, popen=False, gpuIdx=None, **kwargs):
  gpuStr = f"CUDA_VISIBLE_DEVICES={gpuIdx} " if gpuIdx is not None else ''

  # The GPU assignment must sit after the conda hook
  if envDic:
    fullProgram = f'{pwchemPlugin.getEnvActivationCommand(envDic)} && {gpuStr}{programPath} '
  else:
    fullProgram = f'{gpuStr}{programPath}'

  i, finished = 1, False
  while not finished and i <= nMax:
    try:
      if not popen:
        protocol.runJob(fullProgram, progArgs, **kwargs)
      else:
        subprocess.check_call(f'{fullProgram} {progArgs}', shell=True, **kwargs)

      finished = True
    except Exception as e:
      print('Program run failed with exception: ', e)
      i += 1
      time.sleep(sleepTime)

  if i > 1 and i <= nMax:
    print('Program {} run without error after {} trials'.format(fullProgram, i))
  elif i > nMax:
    print('Program {} could not be run without error after {} trials'.format(fullProgram, nMax))

def getVarName(var):
  return [i for i, a in locals().items() if a == var][0]

def getBaseFileName(file):
  '''From a file path, returns the name of the file without the directory:
  /abc/def/file.txt -> filename.txt'''
  return os.path.basename(file.strip())

def getBaseName(file):
  '''From a file path, returns the name of the file without the directory nor the extension:
    /abc/def/filename.txt -> filename'''
  return os.path.splitext(getBaseFileName(file))[0]

def parseAtomStruct(asFile):
  '''Parse an atom struct using biopython'''
  if asFile.endswith('.pdb') or asFile.endswith('.ent'):
    pdbCode = os.path.basename(os.path.splitext(asFile)[0])
    parser = PDBParser().get_structure(pdbCode, asFile)
  elif asFile.endswith('.cif'):
    pdbCode = os.path.basename(os.path.splitext(asFile)[0])
    parser = MMCIFParser().get_structure(pdbCode, asFile)
  else:
    print('Unknown AtomStruct file format')
    parser = None
  return parser

def isHet(residue):
  res = residue.id[0]
  return res != " " and res != "W"

def getLigCoords(asFile, ligName):
  """ Return the coordinates of the ligand specified in the atomic structure file. """
  parser = parseAtomStruct(asFile)
  if parser:
    coords = []
    for model in parser:
      for residue in model.get_residues():
        if residue.resname == ligName:
          for atom in residue:
            coords.append(list(atom.get_coord()))
  return coords

def downloadUrlFile(url, oDir, trials=3):
  '''Downloads a file from its url and return the local file downloaded'''
  coms = f"wget -P {oDir} {url} -q"
  oFile = os.path.join(oDir, getBaseFileName(url))
  i = 0
  while i < trials and not os.path.exists(oFile):
    subprocess.run(coms, shell=True)
    i += 1
  return oFile

def downloadPDB(pdbID, structureHandler=None, outDir='/tmp/'):
  if not structureHandler:
    structureHandler = AtomicStructHandler()

  url = "https://www.rcsb.org/structure/" + str(pdbID)
  try:
    response = requests.get(url)
  except Exception:
    raise Exception("Cannot connect to PDB server")
  if (response.status_code >= 400) and (response.status_code < 500):
    raise Exception("%s is a wrong PDB ID" % pdbID)
  fileName = structureHandler.readFromPDBDatabase(os.path.basename(pdbID), dir=outDir)
  return fileName

def getRawPDBStr(pdbFile, ter=True):
  '''Return the raw PDB/CIF lines from a file (Those starting with ATOM or HETATM) plus TER lines if ter
  '''
  outStr = ''
  with open(pdbFile) as fIn:
    for line in fIn:
      if line.startswith('ATOM') or line.startswith('HETATM') or (ter and line.startswith('TER')):
        outStr += line
  return outStr

def writeRawPDB(pdbFile, outFile, ter=True):
  '''Creates a new pdb with only the ATOM and HETATM lines'''
  with open(outFile, 'w') as f:
    f.write(getRawPDBStr(pdbFile, ter))
  return outFile

def writePDBLine(j):
  '''j: elements to write in the pdb'''
  j[0] = j[0].ljust(6)  # atom#6s
  j[1] = j[1].rjust(5)  # aomnum#5d
  j[2] = j[2].center(4)  # atomname$#4s
  j[3] = j[3].ljust(3)  # resname#1s
  j[4] = j[4].rjust(1)  # Astring
  j[5] = j[5].rjust(4)  # resnum
  j[6] = str('%8.3f' % (float(j[6]))).rjust(8)  # x
  j[7] = str('%8.3f' % (float(j[7]))).rjust(8)  # y
  j[8] = str('%8.3f' % (float(j[8]))).rjust(8)  # z\
  if j[9] != '':
    j[9] = str('%6.2f' % (float(j[9]))).rjust(6)  # occ
  else:
    j[9] = j[9].rjust(6)
  if j[10] != '':
    j[10] = str('%6.2f' % (float(j[10]))).ljust(6)  # temp
  else:
    j[10] = j[10].ljust(6)
  if j[11] != '':
    j[11] = str('%8.3f' % (float(j[11]))).rjust(10)
  else:
    j[11] = j[11].rjust(10)
  j[12] = j[12].rjust(2)  # elname
  return "%s%s %s %s %s%s    %s%s%s%s%s%s%s\n" % \
         (j[0], j[1], j[2], j[3], j[4], j[5], j[6], j[7], j[8], j[9], j[10], j[11], j[12])

def writeCIFLine(idx,  # atom serial number
          atomName,  # atom name, e.g., C1
          resName,  # residue name, e.g., STP
          chainId,  # asym_id, e.g., A
          entityId,  # entity ID, usually 1 for small molecules
          resSeq,  # residue sequence number
          x, y, z,  # coordinates
          occupancy=1.0,
          bFactor=1.0,
          altId='.',
          pdbInsCode='?',
          modelNum=1,
          typeSymbol='C'
  ):
    """
    Return a CIF HETATM line in the specified _atom_site order.
    """
    # Ensure numeric values
    x, y, z = float(x), float(y), float(z)
    occupancy = float(occupancy)
    bFactor = float(bFactor)
    idx = int(idx)
    resSeq = int(resSeq)
    modelNum = int(modelNum)

    # authAsymId and authSeqId are usually the same as label_asym_id and label_seq_id
    authAsymId = chainId
    authSeqId = resSeq

    # Build CIF line with proper formatting
    line = (
      f"HETATM {idx} {typeSymbol:<2} {atomName:<4} {altId:1} "
      f"{resName:<3} {chainId:1} {resSeq:>4} {pdbInsCode:1} "
      f"{x:8.3f} {y:8.3f} {z:8.3f} {authAsymId:1} {authSeqId:>4} "
      f"{pdbInsCode:1} {occupancy:5.2f} {bFactor:6.2f} {modelNum:2d}\n"
    )
    return line


def splitPDBLine(line, rosetta=False):
  if line.startswith(("ATOM", "HETATM")):
    atomType = line[0:6].strip()
    atomSerialNumber = line[6:11].strip()
    atomName = line[12:16].strip()
    resName = line[17:20].strip()
    chain = line[21].strip()
    resNumber = line[22:26].strip()
    coorX = line[30:38].strip()
    coorY = line[38:46].strip()
    coorZ = line[46:54].strip()
    occupancy = line[54:60].strip()
    temperatureFact = line[60:66].strip()
    if rosetta:
      segmentIdentifier = line[70:76].strip()
      elementSymbol = line[76:79].strip()
    else:
      segmentIdentifier = line[72:76].strip()
      elementSymbol = line[76:78].strip()
    return [atomType, atomSerialNumber, atomName, resName, chain, resNumber,
            coorX, coorY, coorZ, occupancy, temperatureFact, segmentIdentifier, elementSymbol]
  else:
    return None

def addCifCols(cifDict, col, values, position=-1, copyValues=False):
    '''Add a column to the atom lines of a cifDic.
    The column is added in the desired position (-1 for last).
    Returns the cifDic with the filtered columns
    '''
    nDic, copied = {}, False
    for i, (key, vals) in enumerate(cifDict.items()):
      if copyValues and not copied:
        values = cifDict[values]
        copied = True
      elif not isinstance(values, list):
        values = [str(values) for _ in range(len(vals))]
      if i == position:
        nDic[col] = list(map(str, values))
      nDic[key] = vals

    if position == -1:
      nDic[col] = list(map(str, values))

    return nDic

def filterCifCols(cifDict, cols):
    '''Filters the columns of a cifDic to keep only "cols"
    Returns the cifDic with the filtered columns
    '''
    filtDic = {col: cifDict[col] for col in cols if col in cifDict}
    return filtDic

def writeCifBlocks(cifDic):
    '''From a cifDic, generates the string of the cif file
    '''
    lines = ["data_example", "loop_"]
    for key in cifDic:
      lines.append(key)
    # assume all columns have the same length
    nRows = len(next(iter(cifDic.values())))
    for i in range(nRows):
      row = [cifDic[key][i] for key in cifDic]
      lines.append("\t".join(row))
    return "\n".join(lines) + '\n'

def splitFile(inFile, b=None, n=None, oDir=None, ext=None, pref=None, remove=True):
  '''Split file into a) n files or b) files of size b (MB)
  '''
  assert b is not None or n is not None
  if ext is None:
    ext = os.path.splitext(inFile)[1]
  if oDir is None:
    oDir = os.path.dirname(inFile)
  if pref is None:
    pref = getBaseName(inFile)

  if n:
    arg = f'-n l/{n}'
  elif b:
    arg = f'-C{b}m'

  subprocess.check_call(f'split {arg} {inFile} {pref}', shell=True, cwd=oDir)

  oFiles, i = [], 1
  for file in os.listdir(oDir):
    if pref in file and file != getBaseFileName(inFile):
      nBase = f'{pref}_{i}{ext}'
      file = os.path.join(oDir, file)
      oFile = os.path.join(oDir, nBase)
      os.rename(file, oFile)
      i += 1
      oFiles.append(oFile)

  if remove:
    os.remove(inFile)
  return oFiles

def mergeSDFs(sdfFiles, outFile=None, oDir=''):
  inTexts = []
  for inFile in sdfFiles:
    with open(inFile) as f:
      inTexts.append(f.read().strip())

  outFile = os.path.join(oDir, f'mergedFiles{os.path.splitext(inFile)[-1]}') if outFile is None else outFile
  with open(outFile, 'w') as fo:
    fo.write('\n'.join(inTexts))
  return outFile

def mergePDBs(fn1, fn2, fnOut, hetatm2=False):
  with open(fnOut, 'w') as f:
    with open(fn1) as f1:
      for line in f1:
        if line.strip() != 'END' and not line.startswith('CONECT'):
          f.write(line)

    with open(fn2) as f2:
      for line in f2:
        if hetatm2 and line.startswith('ATOM'):
          sLine = splitPDBLine(line)
          sLine[0] = 'HETATM'
          line = writePDBLine(sLine)
        f.write(line)

def getScipionObj(value):
  if isinstance(value, Object):
    return value
  elif isinstance(value, int):
    return Integer(value)
  elif isinstance(value, float):
    return Float(value)
  elif isinstance(value, str):
    return String(value)
  else:
    return None


def setAttribute(obj, label, value):
  if value is None:
    return
  setattr(obj, label, getScipionObj(value))


def copyAttribute(src, dst, label, default=None):
  setAttribute(dst, label, getattr(src, label, default))


def createColorVectors(nColors):
  sampling = [a / 10 for a in range(1, 10)]
  colors = []
  while len(colors) < nColors:
    newColor = rd.sample(sampling, 3)
    if newColor not in colors:
      colors += [newColor]
  return colors

def createSurfacePml(pockets):
  pdbFile = pockets.getProteinFile()
  colors = createColorVectors(len(pockets))
  surfaceStr = ''
  for i, pock in enumerate(pockets):
    pId = pock.getObjId()
    surfAtomIds = str(list(map(int, pock.getDecodedCAtoms()))).replace(' ', '')
    surfaceStr += PML_SURF_EACH.format(pId, colors[i], pId, surfAtomIds, pId, pId)

  return PML_SURF_STR.format(pdbFile, surfaceStr)


def writeSurfPML(pockets, pmlFileName):
  with open(pmlFileName, 'w') as f:
    f.write(createSurfacePml(pockets))

def pdbFromASFile(inFile, oFile, atomStruct=None):
  _, ext = os.path.splitext(inFile)
  if ext.lower() in ['.cif', '.mmcif']:
      toPdb(inFile, oFile)

  elif atomStruct and str(type(atomStruct).__name__) == 'SchrodingerAtomStruct':
      atomStruct.convert2PDB(outPDB=oFile)

  elif ext == '.pdbqt':
      pdbFile = os.path.abspath(oFile)
      args = ' -ipdbqt {} -opdb -O {}'.format(os.path.abspath(inFile), pdbFile)
      runOpenBabel(None, args=args, cwd=os.path.dirname(oFile), popen=True)

  else:
      shutil.copy(inFile, oFile)
  return oFile

def cifFromASFile(inFile, oFile, atomStruct=None):
  '''Convert Atomic Structure files (PDB, CIF, MAE...) to CIF. If MAE, the AtomStruct object is needed'''
  _, ext = os.path.splitext(inFile)

  if ext == '.pdbqt':
    pdbFile = os.path.abspath(inFile.replace('.pdbqt', '.pdb'))
    args = ' -ipdbqt {} -opdb -O {}'.format(os.path.abspath(inFile), pdbFile)
    runOpenBabel(None, args=args, cwd=os.path.dirname(oFile), popen=True)
    ext, inFile = '.pdb', pdbFile

  if ext.lower() in ['.ent', '.pdb']:
      toCIF(inFile, oFile)

  elif atomStruct and str(type(atomStruct).__name__) == 'SchrodingerAtomStruct':
      atomStruct.convert2(outPDB=oFile)

  else:
      shutil.copy(inFile, oFile)

  return oFile

def pdbqt2other(protocol, pdbqtFile, otherFile):
  '''Convert pdbqt to pdb or others using openbabel (better for AtomStruct)'''
  inExt = os.path.splitext(os.path.basename(otherFile))[1]
  if inExt not in ['.pdb', '.mol2', '.sdf', '.mol']:
    inExt, otherFile = 'pdb', otherFile.replace(inExt, '.pdb')

  args = ' -ipdbqt {} -o{} -O {}'.format(os.path.abspath(pdbqtFile), inExt[1:], otherFile)
  runOpenBabel(protocol=protocol, args=args, popen=True)
  return os.path.abspath(otherFile)

def molsPDBQT2PDB(protocol, oriFiles, oDir):
  molFiles = []
  for molFile in oriFiles:
    molFile = os.path.abspath(molFile)
    if molFile.endswith('.pdbqt'):
      inpPDBFile = os.path.abspath(os.path.join(oDir, os.path.basename(molFile).split('.')[0] + '.pdb'))
      args = ' -ipdbqt {} -opdb -O {}'.format(os.path.abspath(molFile), inpPDBFile)
      runOpenBabel(protocol=protocol, args=args, cwd=oDir)
      molFile = inpPDBFile

    molFiles.append(molFile)
  return molFiles

def addHydrogensToMol(protocol, outDir, outFile, outFormat='.sdf', restIdx=False, popen=False):
  def writeAddHParamsFile(outDir, molFn, outFormat, restIdx):
    oFile = os.path.join(outDir, 'addHydrogensParams.txt')
    with open(oFile, 'w') as f:
      f.write(f"ligandFiles: {molFn}\n")

      f.write(f'outputDir: {outDir}\n')
      f.write(f'doHydrogens: True\n')
      f.write(f'doGasteiger: True\n')
      f.write(f'outputFormat: {outFormat}\n')
      f.write(f'restoreIdx: {restIdx}\n')
    return oFile

  paramFile = writeAddHParamsFile(outDir, outFile, outFormat, restIdx)
  pwchemPlugin.runScript(protocol, 'rdkit_addHydrogens.py', paramFile, env=RDKIT_DIC, cwd=outDir, popen=popen)
  return outFile


def convertToSdf(protocol, molFile, sdfFile=None, overWrite=False, addHydrogens=False):
  '''Convert molecule files to sdf using openbabel'''

  if molFile.endswith('.sdf'):
    if sdfFile:
      shutil.copy(molFile, sdfFile)
      molFile = sdfFile
    return molFile
  if not sdfFile:
    baseName = getBaseName(molFile)
    outDir = os.path.abspath(protocol._getTmpPath())
    sdfFile = os.path.abspath(os.path.join(outDir, baseName + '.sdf'))
  else:
    baseName = getBaseName(sdfFile)
    outDir = os.path.abspath(os.path.dirname(sdfFile))

  if not os.path.exists(sdfFile) or overWrite:
    done = False
    if molFile.endswith('.pdbqt'):
        try:
          from autodock import Plugin as autodockPlugin
          autodockPlugin.convertPDBQT2SDF(protocol, molFile, sdfFile)
          done = True
        except:
          pass
    if not done:
      inMol = os.path.abspath(molFile)
      if molFile.endswith('.cif'):
        inMol = fixCifElementCase(inMol, outDir)
      args = f' -i "{inMol}" -of sdf --outputDir "{os.path.abspath(outDir)}" ' \
             f'--outputName {baseName} --overWrite'
      pwchemPlugin.runScript(protocol, 'obabel_IO.py', args, env=OPENBABEL_DIC, cwd=outDir, popen=True)
  if addHydrogens:
    addHydrogensToMol(protocol, outDir, sdfFile)

  return sdfFile

def getExtensionsFiles(molList, formats):
  '''Return in different lists the files with the specified formats
  and the rest'''
  extMols, otherMols = [], []
  for mol in molList:
    molFile = os.path.abspath(mol.getPoseFile())
    if molFile.endswith(formats):
      extMols.append(molFile)
    else:
      otherMols.append(molFile)
  return extMols, otherMols

def getMAEMoleculeFiles(molList):
  '''Return in different lists the mae and non-mae files'''
  maeMols, otherMols = [], []
  for mol in molList:
    molFile = os.path.abspath(mol.getPoseFile())
    if '.mae' in molFile:
      maeMols.append(mol.clone())
    else:
      otherMols.append(mol.clone())
  return maeMols, otherMols

def runOpenBabel(protocol, args, cwd='/tmp', popen=False):
  pwchemPlugin.runOPENBABEL(protocol=protocol, args=args, cwd=cwd, popen=popen)

def splitConformerFile(confFile, outDir):
  writtenFiles = []
  fnRoot, ext = os.path.splitext(os.path.split(confFile)[1])
  if '_prep_' in fnRoot:
    fnRoot = fnRoot.split('_prep')[0]
  elif '_conformers' in fnRoot:
    fnRoot = fnRoot.split('_conformers')[0]
  iConf, lastRemark, towrite = 1, True, ''
  with open(confFile) as fConf:
    for line in fConf:
      if line.startswith(confFirstLine[ext]):
        if lastRemark:
          towrite += line
        else:
          newFile = os.path.join(outDir, '{}-{}{}'.format(fnRoot, iConf, ext))
          writtenFiles.append(newFile)
          writeFile(towrite, newFile)
          towrite, lastRemark = line, True
          iConf += 1
      else:
        towrite += line
        lastRemark = False
  newFile = os.path.join(outDir, '{}-{}{}'.format(fnRoot, iConf, ext))
  writeFile(towrite, newFile)
  writtenFiles.append(newFile)
  return writtenFiles

def appendToConformersFile(confFile, newFile, outConfFile=None, beginning=True):
  '''Appends a molecule to a conformers file.
    If outConfFile == None, the output conformers file path is the same as as the start'''
  rename = False
  if outConfFile == None:
    iExt = os.path.splitext(confFile)[1]
    outConfFile = confFile.replace(iExt, '_aux' + iExt)
    rename = True

  with open(outConfFile, 'w') as f:
    with open(newFile) as fNew:
      newStr = fNew.read()
    with open(confFile) as fConf:
      confStr = fConf.read()

    if beginning:
      f.write(newStr)
      f.write(confStr)
    else:
      f.write(confStr)
      f.write(newStr)

  if rename:
    os.rename(outConfFile, confFile)
    return confFile

  return outConfFile

def writeFile(towrite, file):
  with open(file, 'w') as f:
    f.write(towrite)

def getProteinMaxDiameter(protFile):
  protCoords = np.array(getPDBCoords(protFile))
  minCoords, maxCoords = protCoords.min(axis=0), protCoords.max(axis=0)
  return max(maxCoords - minCoords)

def getPDBCoords(pdbFile):
  coords = []
  with open(pdbFile) as f:
    for line in f:
      if line.startswith('HETATM') or line.startswith('ATOM'):
        line = splitPDBLine(line)
        coords.append((float(line[6]), float(line[7]), float(line[8])))
  return coords

##################################################
# ADT grids
def generate_gpf(protFile, spacing, xc, yc, zc, npts, outDir, ligandFns=None, znFFfile=None, addLigTypes=True,
                 allDefAtomTypes=False):
  """
    Build the GPF file that is needed for AUTOGRID to generate the electrostatic grid
    """
  protName = os.path.splitext(os.path.basename(protFile))[0]
  gpfFile = os.path.join(outDir, protName + '.gpf')
  npts = [int(round(n)) for n in npts]

  if allDefAtomTypes:
    ligAtomTypes = ["HD", "C", "A", "N", "NA", "OA", "F", "P", "SA", "S", "Cl", "Br", "I", "Si", "B"]
    protAtomTypes = ["HD", "C", "A", "N", "NA", "OA", "F", "P", "SA", "S", "Cl", "Br", "I", "Mg", "Ca", "Mn", "Fe", "Zn"]
  else:
    protAtomTypes = parseAtomTypes(protFile)

    if ligandFns == None or not addLigTypes:
        ligAtomTypes = 'A C HD N NA OA SA'
    else:
        ligAtomTypes = set([])
        for ligFn in ligandFns:
            ligAtomTypes = ligAtomTypes | parseAtomTypes(ligFn)

        ligAtomTypes = protAtomTypes.union(ligAtomTypes)

  ligAtomTypes = ' '.join(sortSet(ligAtomTypes))
  protAtomTypes = ' '.join(sortSet(protAtomTypes))

  with open(os.path.abspath(gpfFile), "w") as file:
    file.write("npts %s %s %s                        # num.grid points in xyz\n" % (npts[0], npts[1], npts[2]))
    if znFFfile:
        file.write("parameter_file %s                        # force field default parameter file\n" % (znFFfile))
    file.write("gridfld %s.maps.fld                # grid_data_file\n" % (protName))
    file.write("spacing %s                          # spacing(A)\n" % (spacing))
    file.write("receptor_types %s     # receptor atom types\n" % (protAtomTypes))
    file.write("ligand_types %s       # ligand atom types\n" % (ligAtomTypes))
    file.write("receptor %s                  # macromolecule\n" % (os.path.abspath(protFile)))
    file.write("gridcenter %s %s %s           # xyz-coordinates or auto\n" % (xc, yc, zc))
    file.write("smooth 0.5                           # store minimum energy w/in rad(A)\n")
    for ligType in ligAtomTypes.split():
      file.write("map %s.%s.map                       # atom-specific affinity map\n" % (protName, ligType))
    file.write("elecmap %s.e.map                   # electrostatic potential map\n" % (protName))
    file.write("dsolvmap %s.d.map                  # desolvation potential map\n" % (protName))
    file.write("dielectric -0.1465                   # <0, AD4 distance-dep.diel;>0, constant\n")
    if znFFfile:
        file.write('''nbp_r_eps 0.25 23.2135 12 6 NA TZ\nnbp_r_eps 2.1   3.8453 12 6 OA Zn\nnbp_r_eps 2.25  7.5914 12 6 SA Zn\nnbp_r_eps 1.0   0.0    12 6 HD Zn\nnbp_r_eps 2.0   0.0060 12 6 NA Zn\nnbp_r_eps 2.0   0.2966 12 6  N Zn''')

  return os.path.abspath(gpfFile)


def calculate_centerMass(atomStructFile):
  """
    Returns the geometric center of mass of an Entity (anything with a get_atoms function in biopython).
    Geometric assumes all masses are equal
    """

  try:
    structureHandler = AtomicStructHandler()
    structureHandler.read(atomStructFile)
    centerCoord = structureHandler.centerOfMass(geometric=True)
    structure = structureHandler.getStructure()

    return structure, centerCoord[0], centerCoord[1], centerCoord[2]  # structure, x,y,z

  except Exception as e:
    print("ERROR: ", "A pdb file was not entered in the Atomic structure field. Please enter it.", e)
    return

def calculateCoordLimits(atomStructFile):
  """
    Returns the coordinate limits of an Entity (anything with a get_atoms function in biopython).
    """

  asH = AtomicStructHandler()
  asH.read(atomStructFile)
  struct = asH.getStructure()

  xmin = ymin = zmin = 100000
  xmax = ymax = zmax = -100000
  for atom in struct.get_atoms():
      (x, y, z) = atom.get_coord()
      if x < xmin: xmin = x
      if x > xmax: xmax = x

      if y < ymin: ymin = y
      if y > ymax: ymax = y

      if z < zmin: zmin = z
      if z > zmax: zmax = z

  limitCoords = [(xmin, xmax), (ymin, ymax),  (zmin, zmax)]

  return limitCoords


def parseAtomTypes(pdbqtFile, allowed=None, ignore=['Si', 'B', 'G0', 'CG0', 'G1', 'CG1']):
  atomTypes = set([])
  if pdbqtFile.endswith('.pdbqt'):
    with open(pdbqtFile) as f:
      for line in f:
        if line.startswith('ATOM') or line.startswith('HETATM'):
          pLine = line.split()
          at = pLine[-1]
          if (allowed is None or at in allowed) and at not in ignore:
              atomTypes.add(at)
  else:
      struct = PDBParser().get_structure("SASAstruct", pdbqtFile)

      for atom in struct.get_atoms():
        atomId = atom.get_id()
        if removeNumberFromStr(atomId) not in ignore:
          atomTypes.add(removeNumberFromStr(atomId))

  return atomTypes

def sortSet(seti):
  seti = list(seti)
  seti.sort()
  return seti

class CleanStructureSelect(Select):
  def __init__(self, chainIds, remHETATM, remWATER, het2keep=[], het2rem=[], remAltloc=False):
    self.chainIds = chainIds
    self.remHETATM, self.remWATER = remHETATM, remWATER
    self.het2keep, self.het2rem = het2keep, het2rem
    self.remAltloc = remAltloc

  def accept_chain(self, chain):
    model = chain.get_parent()
    modelChain = f'{model.id}-{chain.id}'
    return not self.chainIds or chain.id in self.chainIds or modelChain in self.chainIds

  def accept_residue(self, residue):
    """ Recognition of heteroatoms - Remove water molecules """
    accept = True
    if self.remWATER and residue.id[0] == 'W':
      accept = False
    elif isHet(residue):
      if (self.remHETATM and residue.resname not in self.het2keep) or \
              (not self.remHETATM and residue.resname in self.het2rem):
        accept = False
    return accept

  def accept_atom(self, atom):
    """ Keep a single conformation of the atoms with alternate locations """
    return not self.remAltloc or not atom.is_disordered() or atom.get_altloc() in [' ', 'A']

def parseRenumberStarts(startStr):
  startStr = str(startStr if startStr is not None else '').strip()
  if not startStr:
    return 1
  if ':' not in startStr:
    return int(startStr)
  starts = {}
  for item in startStr.split(','):
    if item.strip():
      chainId, start = item.split(':')
      starts[chainId.strip()] = int(start)
  return starts

def renumberResidues(struct, select, start=1):
  """ Renumber the residues accepted by select, chain by chain, removing insertion codes.
  start: first number for every chain (int) or per chain ({chainId: firstNumber}, missing chains start at 1) """
  for chain in struct.get_chains():
    if not select.accept_chain(chain):
      continue
    resNum = start.get(chain.id, 1) if isinstance(start, dict) else start
    toRenumber = []
    for res in list(chain):
      copies = res.disordered_get_list() if hasattr(res, "disordered_get_list") else [res]
      if select.accept_residue(copies[0]):
        toRenumber.append((copies, resNum))
        resNum += 1

    usedNums = {r.id[1] for r in chain} | {n for _, n in toRenumber}
    tmpNum = min(usedNums) - len(toRenumber) - 1
    for i, (copies, _) in enumerate(toRenumber):
      for r in copies:
        r.id = (r.id[0], tmpNum - i, ' ')
    for copies, num in toRenumber:
      for r in copies:
        r.id = (r.id[0], num, ' ')

def saveCleanStruct(struct, outFn, select, renumber=False, renumberStart=1):
  if renumber:
    renumberResidues(struct, select, renumberStart)
  io = PDBIO() if outFn.endswith('pdb') else MMCIFIO()
  io.set_structure(struct)
  io.save(outFn, select)

def cleanPDB(structFile, outFn, waters=False, hetatm=False, chainIds=None, het2keep=[], het2rem=[], singleModel=None,
             remAltloc=False, renumber=False, renumberStart=1):
  """ Extraction of the heteroatoms of .pdb files """
  structName = getBaseName(structFile)
  ext = os.path.splitext(structFile)[1]
  if ext in ['.pdb', '.ent', '.pdbqt']:
      struct = PDBParser().get_structure(structName, structFile)
      if singleModel is not None:
          struct = struct[singleModel]
      saveCleanStruct(struct, outFn, CleanStructureSelect(chainIds, hetatm, waters, het2keep, het2rem, remAltloc),
                      renumber, renumberStart)

  elif structFile.endswith('.cif'):
      # Detect multiple blocks
      with open(structFile) as f:
          blockCount = sum(1 for line in f if line.startswith("data_"))

      if blockCount > 1:
          # Call new multi-block handler
          tmpBlocks = splitCIFBlocksToTempFiles(structFile)
          cleanedBlocks = []

          for i, tmp in enumerate(tmpBlocks):
              with open(tmp) as fh:
                  text = fh.read()

              if "_atom_site." not in text:
                  print("DEBUG: Skipping non-atomic CIF block:", tmp)
                  cleanedBlocks.append(tmp)
                  continue

              base, ext = os.path.splitext(outFn)
              tmpOut = f"{base}.block{i}{ext}"

              cleanPDB(
                  tmp, tmpOut,
                  waters=waters,
                  hetatm=hetatm,
                  chainIds=chainIds,
                  het2keep=het2keep,
                  het2rem=het2rem,
                  singleModel=singleModel,
                  remAltloc=remAltloc,
                  renumber=renumber,
                  renumberStart=renumberStart
              )
              cleanedBlocks.append(tmpOut)

          with open(outFn, "w") as out:
              for fn in cleanedBlocks:
                  with open(fn) as f:
                      out.writelines(f.readlines())
                  out.write("#\n")

      else:
          struct = MMCIFParser().get_structure(structName, structFile)
          if singleModel is not None:
              struct = struct[singleModel]
          saveCleanStruct(struct, outFn, CleanStructureSelect(chainIds, hetatm, waters, het2keep, het2rem, remAltloc),
                          renumber, renumberStart)

  else:
      print('Unknown format for file ', structFile)
      exit()
  return outFn

def splitCIFBlocksToTempFiles(cifFile):
    with open(cifFile) as f:
        blocks = splitCifBlocks(f.readlines())

    tmpFiles = []
    for block in blocks:
        tmp = tempfile.NamedTemporaryFile(
            suffix=".cif", delete=False, mode="w"
        )
        tmp.writelines(block)
        tmp.close()
        tmpFiles.append(tmp.name)

    return tmpFiles

def keepAtom(fields, colIdx, chainIds, waters, hetatm, het2keep, het2rem):
    group = fields[colIdx["group_PDB"]]
    resname = fields[colIdx["label_comp_id"]]
    chain = fields[colIdx["label_asym_id"]].upper()

    if chainIds and chain not in chainIds:
        return False

    isWater = resname in ("HOH", "WAT", "H2O")
    if waters and isWater:
        return False

    if group == "HETATM":
        if hetatm:
            return resname in het2keep
        return resname not in het2rem

    return True

def splitCifBlocks(lines):
    blocks, current = [], []
    for line in lines:
        if line.startswith("data_"):
            if current:
                blocks.append(current)
            current = [line]
        else:
            current.append(line)
    if current:
        blocks.append(current)
    return blocks

def removeStartWithLines(inFile, start):
  '''Remove the lines in a file starting with a certain string'''
  subprocess.check_call(f"sed -i '/^{start}/d' {inFile} ", shell=True)

def obabelMolConversion(mol, outFormat, outDir, pose=False):
  '''Converts a molecule into the specified format using OBabel binary'''
  outFormat = outFormat[1:] if outFormat.startswith('.') else outFormat
  molFile = os.path.abspath(mol.getFileName()) if not pose else os.path.abspath(mol.getPoseFile())
  inName, inExt = os.path.splitext(os.path.basename(molFile))
  oFile = os.path.abspath(os.path.join(outDir, f'{inName}.{outFormat}'))

  if not molFile.endswith(f'.{outFormat}'):
    args = f' -i{inExt[1:]} {os.path.abspath(molFile)} -o{outFormat} -O {oFile}'
    runOpenBabel(protocol=None, args=args, cwd=outDir, popen=True)
    if outFormat == 'mol2':
      relabelMapAtomsMol2(oFile)
  else:
    os.link(molFile, oFile)
  return oFile

def relabelAtomsMol2(atomFile, i=''):
  '''Relabel the atom names so each atom type goes from 1 to x, so if there is only one oxygen named O7,
  it will be renamed to O1'''
  atomCount = {}
  auxFile = os.path.join(os.path.dirname(atomFile), f'{getBaseName(atomFile)}_aux{i}.mol2')
  atomLines = False
  with open(auxFile, 'w') as fOut:
    with open(atomFile) as fIn:
      for line in fIn:
        if atomLines and line.startswith('@<TRIPOS>'):
          atomLines = False

        if atomLines:
          atom = removeNumberFromStr(line.split()[1])
          if atom in atomCount:
            atomCount[atom] += 1
          else:
            atomCount[atom] = 1
          line = line[:8] + ' ' * (2 - len(atom)) + atom + str(atomCount[atom]).ljust(8) + line[18:]

        if line.startswith('@<TRIPOS>ATOM'):
          atomLines = True

        fOut.write(line)

  shutil.move(auxFile, atomFile)
  return atomFile

def relabelAtomsPDB(atomFile, i='', atomType=''):
  '''Relabel the atom names so each atom type goes from 1 to x, so if there is only one oxygen named O7,
    it will be renamed to O1'''
  atomCount = {}
  auxFile = os.path.join(os.path.dirname(atomFile), f'{getBaseName(atomFile)}_aux{i}.pdb')
  with open(auxFile, 'w') as fOut:
    with open(atomFile) as fIn:
      for line in fIn:
        if line.startswith('ATOM') or line.startswith('HETATM'):
          sLine = splitPDBLine(line)
          if atomType:
            sLine[0] = atomType

          atomName = sLine[2]
          atomSymbol = removeNumberFromStr(atomName)

          # OpenBabel writes '*' as element for the atom types it does not know
          if sLine[12] in ['', '*']:
            sLine[12] = atomSymbol

          if atomSymbol not in atomCount:
            atomCount[atomSymbol] = 0
          atomCount[atomSymbol] += 1

          atomName = f'{atomSymbol}{atomCount[atomSymbol]}'
          sLine[2] = atomName
          line = writePDBLine(sLine)
        fOut.write(line)

  shutil.move(auxFile, atomFile)
  return atomFile

def invertDic(d):
    di = {}
    for k, v in d.items():
        di[v] = k
    return di

def relabelMapAtomsMol2(atomFile, i=''):
  '''Relabel the atom names according to a mapping dictionary.'''
  atomCount = {}
  auxFile = atomFile.replace(os.path.basename(atomFile), '{}_aux{}.mol2'.format(os.path.basename(atomFile), i))
  atomLines = False
  with open(auxFile, 'w') as fOut:
    with open(atomFile) as fIn:
      for line in fIn:
        if atomLines and line.startswith('@<TRIPOS>'):
          atomLines = False

        if atomLines:
            atomName = line.split()[1]
            atomType = removeNumberFromStr(atomName)

            atomCount[atomType] = 1 if atomType not in atomCount else atomCount[atomType] + 1
            atomName = atomName if atomType != atomName else atomName + str(atomCount[atomType])

            line = line[:8] + ' ' * (2 - len(atomType)) + atomName.ljust(8 + len(atomType)) + line[18:]

        if line.startswith('@<TRIPOS>ATOM'):
            atomLines = True

        fOut.write(line)

  shutil.move(auxFile, atomFile)
  return atomFile

def removeNumberFromStr(s):
  newS = ''
  for i in s:
    if not i.isdigit():
      newS += i
  return newS

def getNumberFromStr(s):
  num = ''
  for i in s:
    if i.isdigit():
      num += i
  return num

def calculateDistance(coord1, coord2):
  dist = 0
  if len(coord1) != len(coord2):
    print('ERROR: coordinates of different size')
    return None
  for c1, c2 in zip(coord1, coord2):
    dist += (c1 - c2) ** 2
  return dist ** (1 / 2)

def calculateRMSD(coords1, coords2):
  rmsd = 0
  for c1, c2 in zip(coords1, coords2):
    if len(c1) != len(c2):
      print('ERROR: coordinates of different size')
      return None
    for x1, x2 in zip(c1, c2):
      rmsd += (x1 - x2) ** 2
  return (rmsd / len(coords2)) ** (1 / 2)

def calculateRMSDKeys(coordDic1, coordDic2):
  '''Calculate the RMSD from two dic containing coordinates, using the keys of the
    first one
    '''
  rmsd, count = 0, 0
  for k in coordDic1:
    if k in coordDic2:
      c1, c2 = coordDic1[k], coordDic2[k]
      if len(c1) != len(c2):
        print('ERROR: coordinates of different size')
        return None
      for x1, x2 in zip(c1, c2):
        rmsd += (x1 - x2) ** 2
      count += 1
  return (rmsd / count) ** (1 / 2)

def buildMolDic(mols):
  '''Builds two dictionaries dividing the molecules by molNames such as:
  molFileDic = {molName1: [molFiles2], molName2: [molFiles2]}
  molDic = {molName1: [mols1], molName2: [mols2]}
  '''
  molFileDic, molDic = {}, {}
  for mol in mols:
    molName = mol.getMolName()
    if molName not in molFileDic:
      molFileDic[molName] = [os.path.abspath(mol.getPoseFile())]
      molDic[molName] = [mol]
    else:
      molFileDic[molName].append(os.path.abspath(mol.getPoseFile()))
      molDic[molName].append(mol)
  return molFileDic, molDic

def parseRMSDs(rmsdFile):
  '''Parse RMSDs from a file geenrated by runRdkitRMSD'''
  rmsds = []
  with open(rmsdFile) as f:
    f.readline()
    for line in f:
      rmsds.append(float(line.strip().split()[-1]))
  return rmsds

def runRdkitRMSD(targetsTuple):
    molName, targetFiles = targetsTuple

    scriptName = 'rmsd_molecules.py'
    programCall = f'python {pwchemPlugin.getScriptsDir(scriptName)}'
    result = pwchemPlugin.runCondaCommand(None, f'{" ".join(targetFiles)}', RDKIT_DIC,
                                          programCall, retOut=True)

    result = {molName: list(map(float, eval(result)))}
    return result

def runParallelRdkitRMSD(mols, nJobs=1):
  molFileDic, _ = buildMolDic(mols)

  iterInput = [(molName, targetFiles) for molName, targetFiles in molFileDic.items()]
  rmsdLists = runInParallel(runRdkitRMSD, paramList=iterInput, jobs=nJobs)
  rmsdDic = {k: v for d in rmsdLists for k, v in d.items()}

  return rmsdDic

def runParallelRdkitRMSDtoReference(mols, referenceFile=None, nJobs=1):
  molFileDic, _ = buildMolDic(mols)
  rmsdDic = {}
  for molName, targetFiles in molFileDic.items():
      if referenceFile:
        inputIter = [(referenceFile, targetFiles)]
      else:
        inputIter = []
        for i, refFile in enumerate(targetFiles):
            restTargets = targetFiles[i+1:]
            if restTargets:
                inputIter.append([refFile, restTargets])
      results = runInParallel(runRdkitRMSD, paramList=inputIter, jobs=nJobs)
      rmsdDic[molName] = [item for sublist in results for item in sublist]

  return rmsdDic

################# UTILS Sequence Object ################
def getSequenceFastaName(sequence):
  '''Return a fasta name for the sequence.
    Priorizes the Id; if None, just "sequence"'''
  return cleanPipeIds(sequence.getId()) if sequence.getId() is not None else 'sequence'

def cleanPipeIds(idStr):
  '''Return a guessed ID when they contain "|"'''
  seqId = idStr.strip()
  if '|' in seqId:
    seqId = seqId.split('|')[1]
  return seqId

def groupConsecutiveIdxs(idxs):
    idxs.sort()
    groups, newGroup = [], []
    for idx in idxs:
      idx = int(idx)
      if not newGroup or idx - 1 == newGroup[-1]:
        newGroup.append(idx)
      else:
        groups.append(newGroup)
        newGroup = [idx]
    groups.append(newGroup)
    return groups

def natural_sort(listi, rev=False):
  '''Sort a list of strs containing numbers, taking into account that number real value
  [A3, A1, B2, B4] -> [A1, A3, B2, B4]
  '''
  convert = lambda text: int(text) if text.isdigit() else text.lower()
  alphanumKey = lambda key: [convert(c) for c in re.split('(\d+)', key)]
  return sorted(listi, key=alphanumKey, reverse=rev)

def numberSort(strings, rev=False):
  '''Sort a list of strs containing numbers, taking into account only that number real value,
  ignoring the letter part
  [A3, A1, B2, B4] -> [A1, B2, A3, B4]
  '''
  def keyFunct(string):
    # Use regular expression to extract the numeric part of the string
    match = re.search(r'\d+', string)
    if match:
      return int(match.group())
    else:
      return float('inf')  # If there are no numbers, put at the end

  return sorted(strings, key=keyFunct, reverse=rev)

def unifyAttributes(itemList):
  '''Unify the attributes of the objects in a list by setting the missing ones with None so all items
  end up having all the attributes'''
  attributes = getAllItemAttributes(itemList)
  for item in itemList:
    for attr in attributes:
      if not hasattr(item, attr):
        item.__setattr__(attr, attributes[attr])
  return itemList

def getAllItemAttributes(itemList):
  attributes = {}
  for item in itemList:
    newAttrs = getItemAttributes(item)
    attributes.update(newAttrs)
  return attributes

def getItemAttributes(item):
  '''Return a dic with the attributes of an object and its values set to None in the specified type'''
  attributes = {}
  attrKeys = item.getObjDict().keys()
  for attrK in attrKeys:
    if attrK not in attributes and hasattr(item, attrK):
      value = item.__getattribute__(attrK)
      attributes[attrK] = value.clone()
      attributes[attrK].set(None)
  return attributes

def fillEmptyAttributes(inputSets):
  '''Fill all items with empty attributes'''
  attributes = getAllAttributes(inputSets)
  for inSet in inputSets:
    for item in inSet.get():
      for attr in attributes:
        if not hasattr(item, attr):
          item.__setattr__(attr, attributes[attr])
  return inputSets

def getAllAttributes(inputSets):
  '''Return a dic with {attrName: ScipionObj=None}'''
  attributes = {}
  for inpSet in inputSets:
    if isinstance(inpSet, Pointer):
      inpSet = inpSet.get()
    item = inpSet.getFirstItem()
    attributes.update(getItemAttributes(item))
  return attributes

def addToDic(dic, key, item):
  '''Add an element to a dic list creting it if the key was not there'''
  if key in dic:
    dic[key].append(item)
  else:
    dic[key] = [item]
  return dic

def clusterSurfaceCoords(surfCoords, intraDist):
  clusters = []
  for coord in surfCoords:
    newClusters = []
    newClust = [coord]
    for clust in clusters:
      merge = False
      for cCoord in clust:
        dist = calculateDistance(coord, cCoord)
        if dist < intraDist:
          merge = True
          break

      if merge:
        newClust += clust
      else:
        newClusters.append(clust)

    newClusters.append(newClust)
    clusters = newClusters.copy()
  return clusters

def createPocketFile(coords, pocketK, oFile):
  cifCols = '\n'.join(CIF_DEF_COLS)
  outStr = CIF_DEF_HEADER.format(cifCols)

  for i, coord in enumerate(coords):
    replacements = [str(i + 1), f'C{i + 1}', 'STP', 'C', 1, pocketK, *coord]
    cifLine = writeCIFLine(*replacements)
    outStr += cifLine

  with open(oFile, 'w') as f:
    f.write(outStr)

def parseResidueCoords(asFile):
  '''Maps every residue of a structure file (all chains) to its atom coordinates,
  as {"chainId_resNum": [[x, y, z], ...]}'''
  resCoordsDic = {}
  parser = PDBParser if asFile.endswith(('.pdb', '.pdbqt')) else MMCIFParser
  struct = parser(QUIET=True).get_structure(getBaseName(asFile), asFile)[0]
  for chain in struct.get_chains():
    for res in chain.get_residues():
      resCoordsDic[f'{chain.id}_{res.get_id()[1]}'] = [a.get_coord().tolist() for a in res.get_atoms()]
  return resCoordsDic

################# Chain renaming #####################
PDB_CHAIN_FORMATS = ['.pdb', '.ent', '.pdbqt']
CIF_CHAIN_FORMATS = ['.cif', '.mmcif']
CHAIN_NAME_POOL = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789'

def defaultChainName(segmentIdx):
  return CHAIN_NAME_POOL[(int(segmentIdx) - 1) % len(CHAIN_NAME_POOL)]

def _readPDBChainAtoms(structFile):
  with open(structFile) as f:
    lines = f.readlines()

  atoms, modelIdx, runIdx, curRun = [], -1, 0, None
  for i, line in enumerate(lines):
    rec = line[:6].strip()
    if rec == 'MODEL':
      modelIdx += 1
      curRun = None
    elif rec == 'ENDMDL':
      curRun = None
    elif rec == 'TER':
      if curRun is not None and len(line) > 21:
        atoms.append({'line': i, 'model': curRun[1][0], 'chain': curRun[1][1], 'run': curRun[0],
                      'het': None, 'res': None})
      curRun = None
    elif rec in ['ATOM', 'HETATM', 'ANISOU'] and len(line) > 21:
      model, chain = max(modelIdx, 0), line[21]
      if curRun is None or curRun[1] != (model, chain):
        runIdx += 1
        curRun = (runIdx, (model, chain))
      isAtom = rec in ['ATOM', 'HETATM']
      atoms.append({'line': i, 'model': model, 'chain': chain, 'run': curRun[0],
                    'het': rec == 'HETATM' if isAtom else None, 'res': line[22:27] if isAtom else None})
  return lines, atoms

def _readCIFChainAtoms(structFile):
  cifDic = MMCIF2Dict(structFile)
  chainKey = '_atom_site.auth_asym_id' if '_atom_site.auth_asym_id' in cifDic else '_atom_site.label_asym_id'
  chains = cifDic[chainKey]
  nAtoms = len(chains)
  groups = cifDic.get('_atom_site.group_PDB', ['ATOM'] * nAtoms)
  labels = cifDic.get('_atom_site.label_asym_id', chains)
  models = cifDic.get('_atom_site.pdbx_PDB_model_num', ['1'] * nAtoms)
  resIds = cifDic.get('_atom_site.auth_seq_id', cifDic.get('_atom_site.label_seq_id', ['.'] * nAtoms))
  insCodes = cifDic.get('_atom_site.pdbx_PDB_ins_code', ['?'] * nAtoms)

  modelOrder, atoms = {}, []
  for i in range(nAtoms):
    model = modelOrder.setdefault(models[i], len(modelOrder))
    atoms.append({'line': i, 'model': model, 'chain': chains[i], 'run': labels[i],
                  'het': groups[i] == 'HETATM', 'res': f'{resIds[i]}{insCodes[i]}'})
  return cifDic, chainKey, atoms

def _groupChainSegments(atoms):
  runs = {}
  for atom in atoms:
    key = (atom['model'], atom['run'])
    run = runs.setdefault(key, {'model': atom['model'], 'chain': atom['chain'], 'polymer': False,
                                'residues': set(), 'order': len(runs)})
    if atom['het'] is False:
      run['polymer'] = True
    if atom['res'] is not None:
      run['residues'].add(atom['res'])

  segments, run2seg = {}, {}
  sortedRuns = sorted(runs.items(), key=lambda kv: kv[1]['order'])
  for key, run in sortedRuns:
    if run['polymer']:
      segIdx = len([s for s in segments if s[0] == run['model']]) + 1
      segments[(run['model'], segIdx)] = {'model': run['model'], 'segment': segIdx, 'chain': run['chain'],
                                          'residues': set(run['residues']), 'type': 'polymer'}
      run2seg[key] = segIdx

  for key, run in sortedRuns:
    if run['polymer']:
      continue
    sameChain = [(k, r) for k, r in sortedRuns if r['polymer'] and r['model'] == run['model'] and
                 r['chain'] == run['chain']]
    previous = [kr for kr in sameChain if kr[1]['order'] < run['order']]
    target = previous[-1] if previous else (sameChain[0] if sameChain else None)
    if target:
      segIdx = run2seg[target[0]]
      segments[(run['model'], segIdx)]['residues'] |= run['residues']
    else:
      segIdx = len([s for s in segments if s[0] == run['model']]) + 1
      segments[(run['model'], segIdx)] = {'model': run['model'], 'segment': segIdx, 'chain': run['chain'],
                                          'residues': set(run['residues']), 'type': 'hetero'}
    run2seg[key] = segIdx

  segList = []
  for (model, segIdx), seg in sorted(segments.items()):
    seg = dict(seg)
    seg['residues'] = len(seg['residues'])
    segList.append(seg)
  atomSegs = [run2seg[(atom['model'], atom['run'])] for atom in atoms]
  return segList, atomSegs

def _readChainAtoms(structFile):
  ext = os.path.splitext(structFile)[1].lower()
  if ext in PDB_CHAIN_FORMATS:
    return 'pdb', _readPDBChainAtoms(structFile)
  elif ext in CIF_CHAIN_FORMATS:
    return 'cif', _readCIFChainAtoms(structFile)
  raise ValueError(f'Chain renaming is only available for {PDB_CHAIN_FORMATS + CIF_CHAIN_FORMATS} files, '
                   f'not for {structFile}')

def getChainSegments(structFile, model=None):
  fmt, readData = _readChainAtoms(structFile)
  segments, _ = _groupChainSegments(readData[-1])
  if model is not None:
    segments = [seg for seg in segments if seg['model'] == model]
  return segments

def _completeRenameDic(segments, renameDic):
  if not renameDic:
    renameDic = {seg['segment']: defaultChainName(seg['segment']) for seg in segments}
  return {int(k): str(v).strip() for k, v in renameDic.items()}

def getRenamedSegments(structFile, renameDic=None, keepSegments=None, model=0):
  segments = getChainSegments(structFile, model=model)
  renameDic = _completeRenameDic(segments, renameDic)
  renamed = []
  for seg in segments:
    if keepSegments and seg['segment'] not in keepSegments:
      continue
    seg = dict(seg)
    seg['newChain'] = renameDic.get(seg['segment'], seg['chain'])
    renamed.append(seg)
  return renamed

def renameChains(structFile, outFile, renameDic=None, keepSegments=None):
  fmt, readData = _readChainAtoms(structFile)
  atoms = readData[-1]
  segments, atomSegs = _groupChainSegments(atoms)
  renameDic = _completeRenameDic(segments, renameDic)
  keepSegments = {int(k) for k in keepSegments} if keepSegments else None
  removeIdxs = {atom['line'] for atom, segIdx in zip(atoms, atomSegs)
                if keepSegments is not None and segIdx not in keepSegments}

  if fmt == 'pdb':
    lines = readData[0]
    for atom, segIdx in zip(atoms, atomSegs):
      if segIdx in renameDic:
        line = lines[atom['line']]
        lines[atom['line']] = line[:21] + renameDic[segIdx][0] + line[22:]
    with open(outFile, 'w') as f:
      f.writelines([line for i, line in enumerate(lines) if i not in removeIdxs])
  else:
    cifDic, chainKey, _ = readData
    for atom, segIdx in zip(atoms, atomSegs):
      if segIdx in renameDic:
        cifDic[chainKey][atom['line']] = renameDic[segIdx]

    if removeIdxs:
      nAtoms = len(atoms)
      removedIds = {cifDic['_atom_site.id'][i] for i in removeIdxs} if '_atom_site.id' in cifDic else set()
      for key in [k for k in cifDic if k.startswith('_atom_site.')]:
        if isinstance(cifDic[key], list) and len(cifDic[key]) == nAtoms:
          cifDic[key] = [v for i, v in enumerate(cifDic[key]) if i not in removeIdxs]
      if removedIds and '_atom_site_anisotrop.id' in cifDic:
        keepAniso = [i for i, aId in enumerate(cifDic['_atom_site_anisotrop.id']) if aId not in removedIds]
        for key in [k for k in cifDic if k.startswith('_atom_site_anisotrop.')]:
          cifDic[key] = [cifDic[key][i] for i in keepAniso]

    io = MMCIFIO()
    io.set_dict(cifDic)
    io.save(outFile)
  return outFile

################# Wizard utils #####################
def getChainIds(chainStr):
  '''Parses a line of json with the description of a chain or chains and returns the ids'''
  chainJson = json.loads(chainStr)
  if 'chain' in chainJson:
    chainIds = [chainJson["chain"].upper().strip()]
  elif 'model-chain' in chainJson:
    modelChains = chainJson["model-chain"].upper().strip()
    chainIds = [x.split('-')[1] for x in modelChains.split(',')]
  return chainIds

def calculate_SASA(structFile, outFile):
  if structFile.endswith('.pdb') or structFile.endswith('.ent'):
    p = PDBParser(QUIET=1)
  elif structFile.endswith('.cif'):
    p = MMCIFParser(QUIET=1)
  struct = p.get_structure("SASAstruct", structFile)

  sr = ShrakeRupley()
  sr.compute(struct, level="R")

  with open(outFile, 'w') as f:
    for model in struct:
      for chain in model:
        chainID = chain.get_id()
        for residue in chain:
          resId = residue.get_id()[1]
          f.write('{}:{}\t{}\n'.format(chainID, resId, residue.sasa))

def runInParallel(func, *args, paramList, jobs):
  """
  This function creates a pool of workers to run the given function in parallel.
  Also returns a list with the failed commands.
  """
  # Create a pool of worker processes
  nJobs = len(paramList) if len(paramList) < jobs else jobs
  pool = multiprocessing.Pool(processes=nJobs)

  # Apply the given function to the given param list using the pool
  results = [pool.apply_async(func, args=(param, *args,)) for param in paramList]

  # Initializing list of failed commands
  failedCommands = []

  # Check if any process encountered an error
  for result in results:
    if result.get():
      failedCommands.append(result.get())

  # Close the pool to release resources
  pool.close()

  # Join the pool, waiting for all processes to complete
  pool.join()

  # Return list of failed commands
  return failedCommands

################# Test utils #####################
def assertHandle(func, *args, cwd='', message=''):
  """
  ### This function runs the given assertion and handles the potential error, showing the protocol's error trace instead of a generic assertion.
  ### Note: Only designed to handle the assertions used by protocols.

  #### Params:
  - func (function): A function (assertion) to be executed.
  - *args: All the arguments passed to the function.
  - cwd (str): Optional. Current working directory. Usually protocol's cwd.
  - message (str): Optional. Custom message to display if no error messages were found in stdout/stderr.

  #### Example:
  assertHandle(self.assertIsNotNone, getattr(protocol, 'outputSet', None), cwd=protocol.getWorkingDir())
  """
  # Defining full path to error log
  stderr = os.path.abspath(os.path.join(cwd, 'logs', 'run.stderr'))
  stdout = os.path.abspath(os.path.join(cwd, 'logs', 'run.stdout'))

  # Attempt to run assertion
  try:
    return func(*args)
  except AssertionError:
    # If assertion fails, show error log
    # Getting error logs (stderr has priority over stdout)
    # Most errors are dumped on stderr, while some others on stdout
    errorMessage = ''
    for stdFile in [stderr, stdout]:
      if os.path.exists(stdFile):
        errorMessage = subprocess.run(['cat', stdFile], check=True, capture_output=True).stdout.decode()
        # Sometimes stderr file exists but it is empty, in those cases, fall back to stdout
        if errorMessage:
          break
    if not errorMessage:
      errorMessage = "Something went wrong with the protocol, but there are no stderr/stdout files right now, try manually opening the project to check it."
      if message:
        errorMessage += f"\n{message}"
    raise AssertionError(f"Assertion {func.__name__} failed for the following reasons:\n\n{errorMessage}")

################# File management utils #####################
def removeElements(elements):
  """ This function removes all given files and directories. """
  # Removing selected elements
  for item in elements:
    if os.path.exists(item):
      if os.path.isdir(item):
        shutil.rmtree(item)
      else:
        os.remove(item)

def createMSJDic(protocol):
  msjDic = {}
  for pName in protocol.getStageParamsDic(type='Normal').keys():
    if hasattr(protocol, pName):
      msjDic[pName] = getattr(protocol, pName).get()
    else:
      print('Something is wrong with parameter ', pName)

  for pName in protocol.getStageParamsDic(type='Enum').keys():
    if hasattr(protocol, pName):
      msjDic[pName] = protocol.getEnumText(pName)
    else:
      print('Something is wrong with parameter ', pName)
  return msjDic

########### SEQUENCE INTERACTING MOL UTILS ########
def getFilteredOutput(inSeqs, filtSeqNames, filtMolNames, filtScoreType, scThres):
  '''Filters the setofsequences (inSeqs) to return an array with the interacting molecules scores
  The array is formed only by filt(Seq/Mol)Names and over the scThres score threshold'''
  intDic = inSeqs.getInteractScoresDic()

  seqNames, molNames, scoreTypes = inSeqs.getSequenceNames(), inSeqs.getInteractMolNames(), inSeqs.getScoreTypes()
  seqNames, molNames, scoreType = filterNames(seqNames, molNames, filtSeqNames, filtMolNames, scoreTypes, filtScoreType)

  intAr = formatInteractionsArray(intDic, seqNames, molNames, scoreType)
  intAr, seqNames, molNames= filterScores(intAr, seqNames, molNames, scThres)

  return intAr, seqNames, molNames, scoreType

def filterNames(seqNames, molNames, filtSeqNames, filtMolNames, scoreTypes, filtScoreType):
  if 'All' not in filtSeqNames:
    seqNames = [seqName for seqName in seqNames if seqName in filtSeqNames]

  if 'All' not in filtMolNames:
    molNames = [molName for molName in molNames if molName in filtMolNames]

  for scType in scoreTypes:
      if scType == filtScoreType:
          scoreType = filtScoreType
      else:
          scoreType = None

  return seqNames, molNames, scoreType

def filterScores(intAr, seqNames, molNames, scThres):
  ips, ims = [], []

  for ip, seqName in enumerate(seqNames):
    if any(intAr[ip, :] >= scThres):
      ips.append(ip)

  for im, molName in enumerate(molNames):
    if any(intAr[:, im] >= scThres):
      ims.append(im)

  if len(seqNames) != len(ips):
    seqNames = list(np.array(seqNames)[ips])
    intAr = intAr[ips, :]

  if len(molNames) != len(ims):
    molNames = list(np.array(molNames)[ims])
    intAr = intAr[:, ims]
  return intAr, seqNames, molNames

def formatInteractionsArray(intDic, seqNames, molNames, scoreType):
  intAr = np.zeros((len(seqNames), len(molNames)))
  for i, seqName in enumerate(seqNames):
    for j, molName in enumerate(molNames):
            try:
                # get the numeric value for that score type
                value = intDic[seqName][molName][scoreType]
            except KeyError:
                # if missing, assign NaN
                value = np.nan
            intAr[i, j] = value
  return intAr
  
def normalizeToRange(iterable, normRange=[0, 1]):
  maxIt, minIt = max(iterable), min(iterable)
  return [((normRange[1] - normRange[0]) * (i - minIt)) / (maxIt - minIt) + normRange[0] for i in iterable]

def replaceInFiles(directory, old_string, new_string, file_extension="*"):
  command = f"find {directory} -type f -name '*{file_extension}' -exec sed -i 's/{old_string}/{new_string}/g' {{}} +"
  subprocess.run(command, shell=True, check=True)

def replaceInFile(file, inStr, repStr):
  inStr, repStr = inStr.replace('\n', '\\n'), repStr.replace('\n', '\\n')
  subprocess.check_call(f'''sed -i -z 's/{inStr}/{repStr}/g' {file}''', shell=True)
  return file

def getReplaceCommand(file, inStr, repStr):
  inStr, repStr = inStr.replace('\n', '\\n'), repStr.replace('\n', '\\n')
  quote = "'" if '"' in inStr or '"' in repStr else '"'
  return f'''sed -i -z {quote}s/{inStr}/{repStr}/g{quote} {file}'''

def flipDic(dic):
  return {v:k for k, v in dic.items()}

def fixCifElementCase(cifIn, outDir):
  '''OpenBabel 3.1.1's mmCIF reader mis-parses uppercase two-letter type_symbols
  (e.g. CL -> dummy atom). Biopython's MMCIFIO writes them uppercase, so
  normalize _atom_site.type_symbol casing before OpenBabel conversion.'''
  fixed = os.path.join(os.path.abspath(outDir), getBaseName(cifIn) + '_fixedcase.cif')
  with open(cifIn) as fi, open(fixed, 'w') as fo:
    for line in fi:
      if line.startswith(('ATOM', 'HETATM')):
        parts = line.split()
        if len(parts) > 2:
          parts[2] = parts[2].capitalize()      # type_symbol: CL -> Cl, C -> C
        fo.write(' '.join(parts) + '\n')
      else:
        fo.write(line)
  return fixed