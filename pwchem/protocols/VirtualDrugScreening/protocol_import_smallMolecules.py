# **************************************************************************
# *
# * Authors:     Carlos Oscar Sorzano (coss@cnb.csic.es)
# *              Alberto M. Parra Pérez (amparraperez@gmail.com)
# *              Daniel Del Hoyo (ddelhoyo@cnb.csic.es)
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

import os, requests, glob, re, json, gzip, sys, csv, shutil
from html.parser import HTMLParser
from urllib.parse import urljoin
import random as rd
from itertools import product

from pyworkflow.utils.path import copyFile
from pyworkflow.protocol import params
import pyworkflow.object as pwobj

from pwchem.objects import SmallMolecule, SetOfSmallMolecules
from pwchem import Plugin
from pwchem.utils import performBatchThreading, runInParallel, makeSubsets, downloadUrlFile, getBaseName, splitFile
from pwchem.constants import RDKIT_DIC, OPENBABEL_DIC
from pwchem.protocols.VirtualDrugScreening.protocol_import_molecules_library import ProtChemImportMoleculesLibrary

RDKIT, OPENBABEL = 0, 1
DEFAULT_FORMAT = 'sdf'

NO_PROT, ONE_PROT, PROT_COLUMN = 0, 1, 2
CSV_MAX_ERRORS = 10

libraries = ['ECBL', 'ZINC', 'PubChem']
ECBL, ZINC, PUBCHEM = 0, 1, 2

urlECBLDic = {
  'Bioactive (~5000)': 'https://www.eu-openscreen.eu/fileadmin/user_upload/Video-Content/other_uploads/Pilot_08_09_2021.sdf',
  'Diversity (~10⁵)': 'https://www.eu-openscreen.eu/fileadmin/user_upload/Video-Content/other_uploads/ECBL_08_09_2021.sdf',
  'Fragments (~1000)': 'https://www.eu-openscreen.eu/fileadmin/user_upload/Fragments.sdf'}

urlZINCJsonDic = {'FDA (~1600)': 'https://zinc.docking.org/substances/subsets/fda.json?count=all',
                  'World Not FDA (~2000)': 'https://zinc.docking.org/substances/subsets/world-not-fda.json?count=all',
                  'World (~3600)': 'https://zinc.docking.org/substances/subsets/world.json?count=all',
                  'Investigational only (~3900)': 'https://zinc.docking.org/substances/subsets/investigational-only.json?count=all',
                  'Non-human metabolites (~2000)': 'https://zinc.docking.org/substances/subsets/nonhuman-metabolites.json?count=all',
                  }

pubChemUrl = 'https://ftp.ncbi.nlm.nih.gov/pubchem/Compound_3D/01_conf_per_cmpd/SDF/'

class LinkParser(HTMLParser):
  def __init__(self, baseUrl):
    super().__init__()
    self.links = []
    self.baseUrl = baseUrl

  def handle_starttag(self, tag, attrs):
    if tag == 'a':
      attrs = dict(attrs)
      if 'href' in attrs:
        href = attrs['href']
        if not href.startswith('?'):
          fullUrl = urljoin(self.baseUrl, href)
          self.links.append(fullUrl)

def extractLinks(htmlContent, baseUrl, pattern=r'\.sdf\.gz$'):
  parser = LinkParser(baseUrl)
  parser.feed(htmlContent)

  # Filtrar los enlaces según el patrón
  filteredLinks = [link for link in parser.links if re.search(pattern, link)]
  return filteredLinks

def downloadSDFZINCBatch(zIds, oFileBase, oFormat='sdf'):
  it, zIds = zIds
  url = 'https://zinc20.docking.org/substances/resolved/'
  data = {
    'paste': "\n".join(zIds), 'output_format': oFormat,
    'identifiers': 'y', 'structures': 'y', 'names': 'y',
  }

  response = requests.post(url, data=data)
  oFile = f'{oFileBase}_{it}.{oFormat}'
  with open(oFile, 'wb') as f:
    f.write(response.content)

  return splitZINCSDF(oFile)

def splitZINCSDF(sdfFile, oDir=None, remove=True):
  oFiles = []
  if oDir is None:
    oDir = os.path.dirname(sdfFile)

  with open(sdfFile) as f:
    sdfText = f.read().strip()

  zincPattern = r'<zinc_id>\s*(\(\d+\))\s*\n(.*)\n'
  for molText in sdfText.split('$$$$'):
    molText = molText.strip()
    if molText:
      matches = re.search(zincPattern, molText)
      if matches:
        number, zincId = matches.group(1), matches.group(2)
        molText = molText.replace(number, '(1)')
        molText = f'{zincId}\n\t{molText}\n\n$$$$'

        oFile = os.path.join(oDir, f'{zincId}.sdf')
        with open(oFile, 'w') as f:
          f.write(molText)
        oFiles.append(oFile)

  if remove:
    os.remove(sdfFile)
  return oFiles


def downloadSDFPubChem(url, oDir):
  response = requests.get(url, stream=True)  # Stream to handle large files
  if response.status_code == 200:
    filename = os.path.split(url)[-1]
    gzFile = os.path.join(oDir, filename)
    with open(gzFile, "wb") as f:
      for chunk in response.iter_content(chunk_size=1024):  # Download in chunks
        f.write(chunk)

    os.path.abspath(gunzipFile(gzFile))

  else:
    raise Exception(f"Failed to download {url}")

def gunzipFile(gzFile, remove=True):
  sdfFile = gzFile.replace('.gz', '')
  with gzip.open(gzFile, 'rb') as f:
    sdfText = f.read()
    with open(sdfFile, 'wb') as fo:
      fo.write(sdfText)

  if remove:
    os.remove(gzFile)
  return sdfFile

def readCsvRows(csvFile):
  '''Header and rows (as dictionaries) of a comma separated table'''
  with open(csvFile, newline='', encoding='utf-8-sig') as f:
    reader = csv.DictReader(f)
    rows = [{k.strip(): (v or '').strip() for k, v in row.items() if k} for row in reader]
    header = [h.strip() for h in reader.fieldnames or []]
  return header, rows

def absPath(path):
  return os.path.abspath(os.path.expanduser(path)) if path else None

def uniqueName(name, used):
  '''The name itself the first time it is seen, then name_1, name_2... Registers the result in used'''
  newName, n = name, 0
  while newName in used:
    n += 1
    newName = f'{name}_{n}'
  used.add(newName)
  return newName

def isNumber(value):
  try:
    float(value)
    return True
  except ValueError:
    return False

class ProtChemImportSmallMolecules(ProtChemImportMoleculesLibrary):
  """
  AI Generated:

    ProtChemImportSmallMolecules is a Scipion protocol for importing and/or downloading
    small molecule libraries from multiple sources and formats.

    This protocol supports:
    - Predefined chemical libraries (ECBL, ZINC, PubChem)
    - ZINC subsets, tranches, and SMILES-based reconstruction
    - PubChem chunk sampling with reproducibility via seed
    - Local file import (single or multi-molecule files)
    - CSV table import (SMILES or structure files, with an optional associated protein and extra attributes)
    - Multiple chemistry backends (RDKit or OpenBabel)
    - Optional 3D structure generation and optimization

    Overview
    --------
    The protocol allows users to construct a SetOfSmallMolecules either from local
    files or by downloading curated chemical libraries. It standardizes molecular
    formats and optionally generates 3D conformations for downstream workflows.

    Supported Libraries
    -------------------
    - ECBL:
      European Compound Library subsets (bioactive, diversity, fragments)

    - ZINC:
      Large-scale drug-like compound database with:
      - Predefined subsets
      - SMILES-based reconstruction
      - ZINC20 tranches (size, logP, reactivity, purchasability, PH, charge)

    - PubChem:
      Random sampling of SDF chunks from the PubChem FTP repository

    Input Modes
    -----------
    1. Predefined libraries (download mode)
    2. Local files (user-provided molecules)

    Molecule Processing
    -------------------
    Each molecule undergoes:
    - Format detection and conversion (SDF, MOL2, PDB, SMILES, MAE, etc.)
    - Optional 3D coordinate generation
    - Standardization using RDKit or OpenBabel
    - Name assignment from file or metadata keys

    ZINC Tranche System
    -------------------
    When using ZINC tranches, molecules are selected based on:
    - Molecular size
    - logP
    - Reactivity
    - Purchasability
    - Protonation state (PH)
    - Charge state

    These codes are combined into tranche identifiers to retrieve corresponding
    molecule subsets from ZINC distributed files.

    Workflow
    --------
    1. Select input source (library or local files)
    2. Download or load molecular data
    3. Split data into manageable batches
    4. Convert and standardize molecular structures
    5. Optionally generate 3D conformations
    6. Organize molecules into output directories
    7. Build Scipion SetOfSmallMolecules

    Output
    ------
    outputSmallMolecules:
        A Scipion SetOfSmallMolecules containing standardized molecules with:

        - file-based molecular representation
        - optional metadata (ZINC tranche descriptors)
        - consistent naming and formatting
        - optional 3D coordinates

    Key Features
    ------------
    - Multi-source chemical library support
    - High-throughput batch processing
    - RDKit/OpenBabel backend abstraction
    - PubChem random sampling
    - ZINC tranche-based chemical space exploration
    - Automatic format normalization
    - Optional 3D structure generation
    - Parallel processing support

    Use Cases
    ---------
    - Virtual screening library preparation
    - Drug discovery pipeline setup
    - Chemical space sampling (ZINC/PubChem)
    - Standardization of heterogeneous molecular datasets
    - Large-scale docking preparation workflows

    Notes
    -----
    - Internet access required for library downloads
    - ZINC tranche downloads may generate very large datasets
    - RDKit/OpenBabel must be properly configured in environment
    - 3D generation increases computational cost
    - File naming consistency is important for downstream workflows
  """
  _label = 'import small mols'
  supportedExt = ['smi', 'mol2', 'sdf', 'pdb', 'mae', 'maegz', 'mol', 'pdbqt']
  stepsExecutionMode = params.STEPS_PARALLEL

  def _defineParams(self, form):
    form.addSection(label='Input')

    form.addParam('defLibraries', params.BooleanParam, default=False, label='Download a predefined library: ',
                  help='Download a predefined library from a website')
    group = form.addGroup('Default libraries', condition='defLibraries')
    group.addParam('choicesLibraries', params.EnumParam, default=ECBL,
                   label='Download ligand library: ', condition='defLibraries', choices=libraries,
                   help='Choose the predefined library you want to download.\n'
                        'ECBL: https://www.eu-openscreen.eu/services/compound-collection.html')

    group.addParam('choicesECBL', params.EnumParam, default=0, choices=list(urlECBLDic.keys()),
                   label='Download ECBL library: ', condition=f'defLibraries and choicesLibraries == {ECBL}',
                   help='Choose the predefined library you want to download.\n'
                        'ECBL: https://www.eu-openscreen.eu/services/compound-collection.html')

    group.addParam('fromTranches', params.BooleanParam, default=False,
                   label='Download ZINC tranches: ', condition=f'defLibraries and choicesLibraries == {ZINC}',
                   help='Download base on ZINC tranches (Based on molecular weight and logP) instead of predefined '
                        'small subsets.')

    group.addParam('choicesZINC', params.EnumParam, default=0, choices=list(urlZINCJsonDic.keys()),
                   label='Download ZINC library: ',
                   condition=f'defLibraries and choicesLibraries == {ZINC} and not fromTranches',
                   help='Choose the predefined library you want to download.\n'
                        'ZINC: https://zinc.docking.org/substances/subsets/')

    group.addParam('fromSmiles', params.BooleanParam, default=True,
                   condition=f'defLibraries and choicesLibraries == {ZINC}',
                   label='Format molecule from Smiles: ', expertLevel=params.LEVEL_ADVANCED,
                   help='Download just the smiles from ZINC and then optimize their structure using '
                        'openbabel ort rdkit instead of downloading the structure.')

    groupT = form.addGroup('ZINC20 tranches', condition=f'defLibraries and choicesLibraries == {ZINC} and fromTranches')
    groupT = self._defineZINC20TranchesParams(groupT,
                                             condition=f'defLibraries and choicesLibraries == {ZINC} and fromTranches')

    groupT.addParam('repPH', params.StringParam, label='Representation PH(s): ', expertLevel=params.LEVEL_ADVANCED, default='R, M',
                   condition=f'defLibraries and choicesLibraries == {ZINC} and fromTranches and not fromSmiles',
                   help='Representation at determined PH, comma separated. Possible values: R, M, H, L\n'
                        'Reference (R), Mid (M), High (H) and Low (L)')
    groupT.addParam('repCharge', params.StringParam, label='Allowed charges: ', expertLevel=params.LEVEL_ADVANCED, default='L, M, N, O, P',
                   condition=f'defLibraries and choicesLibraries == {ZINC} and fromTranches and not fromSmiles',
                   help='Allowed charges, comma separated. Possible values: L, M, N, O, P\n'
                        '-2 (L), -1 (M), 0 (O), P (+1) and Q (+2)')

    group.addParam('nChunks', params.IntParam, default=10, label='Number of desired molecule chunks: ',
                   condition=f'defLibraries and choicesLibraries == {PUBCHEM}',
                   help='PubChem database contains around 15M different molecules, stored in 25000 molecule IDs '
                        'chunks. This protocol will sample the desired number of these chunks.')
    group.addParam('pubChemSeed', params.IntParam, default=44, expertLevel=params.LEVEL_ADVANCED,
                   label='Seed for random sampling: ', condition=f'defLibraries and choicesLibraries == {PUBCHEM}',
                   help='The desired number of molecules will be sampled from the PubChem database using this seed')

    form.addParam('fromCsv', params.BooleanParam, default=False, condition='not defLibraries',
                  label='Import from a CSV table: ',
                  help='Import the molecules listed in a column of a CSV table, which can also give the protein '
                       'associated to them and any other property.')
    csvCond = 'not defLibraries and fromCsv'
    group = form.addGroup('CSV table', condition=csvCond)
    group.addParam('csvFile', params.PathParam, condition=csvCond, label='CSV file: ',
                   help='Comma separated table with one molecule per row.')
    group.addParam('molColumn', params.StringParam, default='', condition=csvCond, label='Molecule column: ',
                   help='Column defining the molecules. Each cell is either a SMILES or the path to a structure '
                        'file (%s): it is told by the extension.\n\n'
                        'Empty, it is "smallMoleculeFile", or "poseFile" when a protein is associated to the '
                        'molecules. Use the wizard to choose among the columns of the CSV.' %
                        ', '.join(self.supportedExt))
    group.addParam('nameColumn', params.StringParam, default='molName', condition=csvCond,
                   label='Name column: ',
                   help='Column with the name of each molecule. If the default "molName" is not in the table (or '
                        'a cell is empty) the name is taken from the file, or numbered from the CSV name.\n\n'
                        'Repeated names get a suffix: name, name_1, name_2...')
    group.addParam('protSource', params.EnumParam, default=NO_PROT, condition=csvCond,
                   choices=['No protein', 'One protein for all', 'Column with a protein per molecule'],
                   label='Target protein: ',
                   help='Protein the molecules were docked into. Giving one means the molecules are DOCKED POSES, '
                        'so they must be coordinates files (a SMILES gives an error).')
    group.addParam('protFile', params.PathParam, condition=f'{csvCond} and protSource == {ONE_PROT}',
                   label='Protein file: ', help='Protein target (pdb, cif, pdbqt...) associated to all the molecules.')
    group.addParam('protColumn', params.StringParam, default='proteinFile',
                   condition=f'{csvCond} and protSource == {PROT_COLUMN}', label='Protein column: ',
                   help='Column with the protein file (pdb, cif, pdbqt...) of each molecule.')
    group.addParam('importAttrs', params.BooleanParam, default=False, condition=csvCond,
                   label='Import other columns as attributes: ',
                   help='Add columns of the table to each molecule as attributes (such as an affinity).')
    group.addParam('attrColumns', params.StringParam, default='', condition=f'{csvCond} and importAttrs',
                   label='Scores columns to import: ',
                   help='Comma separated columns to import as attributes. Use the wizard to select one or more '
                        'among the columns of the CSV.\n\nColumns whose values are all numbers are stored as numbers.')

    group = form.addGroup('Local files', condition='not defLibraries and not fromCsv')
    group.addParam('singleFiles', params.BooleanParam, default=True, condition='not defLibraries and not fromCsv',
                   label='Each file is a molecule: ',
                   help='Whether to import each molecule from a file or all molecules stored in a single file')
    group.addParam('filesPath', params.PathParam, condition='singleFiles and not defLibraries and not fromCsv',
                   label="Files directory: ",
                   help="Directory with the files you want to import.\n\n"
                        "The path can also contain wildcards to select"
                        "from several folders. \n\n"
                        "Examples:\n"
                        "  ~/project/data/day??_files/\n"
                        "Each '?' represents one unknown character\n\n"
                        "  ~/project/data/day*_files/\n"
                        "'*' represents any number of unknown characters\n\n"
                        "  ~/project/data/day##_files/\n"
                        "'##' represents two digits that will be used as "
                        "file ID\n\n"
                        "NOTE: wildcard characters ('*', '?', '#') "
                        "cannot appear in the actual path.)")
    group.addParam('filesPattern', params.StringParam, condition='singleFiles and not defLibraries and not fromCsv',
                   label='Pattern: ', default="*",
                   help="Pattern of the files to be imported.\n\n"
                        "The pattern can contain standard wildcards such as\n"
                        "*, ?, etc, or special ones like ### to mark some\n"
                        "digits in the filename as ID.\n\n"
                        "NOTE: wildcards and special characters "
                        "('*', '?', '#', ':', '%') cannot appear in the "
                        "actual path.\n\n"
                        "You may create small molecules from Smiles (.smi), Tripos Mol2 (.mol2), "
                        "SDF (.sdf), Maestro (.mae, .maegz), or PDB blocks (.pdb)")

    group.addParam('filePath', params.PathParam, condition='not singleFiles and not defLibraries and not fromCsv',
                   label='File: ', help='Allowed formats: \n '
                                      ' - SMILES ("SMILES ID" per line, tab separated) \n'
                                      ' - Mol2 (Multiple mol2 file) \n'
                                      ' - SDF (Multiple sdf file)')

    group = form.addGroup('Molecules manager')
    group.addParam('useManager', params.EnumParam, default=0, label='Manage structure using: ',
                   choices=['RDKit', 'OpenBabel'],
                   help='Whether to manage the structure (parse and optimize if needed) using RDKit or OpenBabel')
    group.addParam('make3d', params.BooleanParam, default=False, label='Optimize 3D structure: ',
                   help='Optimize 3D structure of the molecules using manager. Not applied to docked poses '
                        '(CSV with an associated protein), whose coordinates are kept. '
                        'It is automatically done for smi, and very recommendable for 2D structures.\n'
                        'ECBL provide 2D structures.\nZINC provide 3D structures, so this would not be needed')
    group.addParam('nameKey', params.StringParam, default='', label='Molecule name key: ',
                   condition='not singleFiles and not fromCsv', expertLevel=params.LEVEL_ADVANCED,
                   help='Key of the section in the file that defines the name of the molecule. If present,'
                        'it will be used to name molecules')

    form.addParallelSection(threads=4, mpi=1)

  # --------------------------- INSERT steps functions --------------------
  def _insertAllSteps(self):
    if self.isCsv():
      self._insertFunctionStep(self.importCsvStep)
      self._insertFunctionStep(self.createOutputStep)
      return

    if self.defLibraries:
      self._insertFunctionStep(self.downloadStep)
    self._insertFunctionStep(self.formatStep)
    self._insertFunctionStep(self.createOutputStep)

  def downloadStep(self):
    oDir = self._getTmpPath()
    libName = self.getEnumText('choicesLibraries')
    if libName == 'ECBL':
      url = urlECBLDic[self.getEnumText('choicesECBL')]
      r = requests.get(url, allow_redirects=True)
      inFile = self.getDownloadFiles(oDir)[0]
      open(inFile, 'wb').write(r.content)

    elif libName == 'ZINC':
      if not self.fromTranches.get():
        url = urlZINCJsonDic[self.getEnumText('choicesZINC')]
        r = requests.get(url, allow_redirects=True)
        zIds = self.downloadJsonZINC(r, oDir)
        if not self.fromSmiles.get():
          self.downloadSDFThread(zIds, oDir, db=libName)
          os.remove(self.getDownloadFiles(oDir, True)[0])

      else:
        self.getZINC20Range(oDir)

    elif libName == 'PubChem':
      url = self.getPubChemUrls()
      self.downloadSDFThread(url, oDir, db=libName)

  def formatStep(self):
    outDir = os.path.abspath(self._getExtraPath())
    make3d, nameKey = self.make3d.get(), self.getNameKey()
    nt = self.numberOfThreads.get() - 1

    if self.isLocalSingleFiles():
      filesPath, filesPattern = self.filesPath.get(), self.filesPattern.get()
      fnSmalls = [os.path.join(filesPath, filename) for filename in
                  glob.glob(os.path.join(os.getcwd(), filesPath, filesPattern))]
      kwargs = {"make3d": make3d, "nameKey": False, "outDir": outDir,
                "setOutName": True, "multiInput": False, 'dirPerFile': False}

    else:
      fnSmalls = self.getDownloadFiles(self._getTmpPath())
      kwargs = {"make3d": make3d, "nameKey": nameKey, "outDir": outDir,
                "setOutName": False, "multiInput": True, 'dirPerFile': False}
      if self.defLibraries.get() and self.choicesLibraries.get() == ZINC:
        if self.fromTranches.get():
          kwargs['dirPerFile'] = True
        else:
          kwargs['multiInput'] = False
    performBatchThreading(self.formatMolecule, fnSmalls, nt, cloneItem=False, **kwargs)

  def createOutputStep(self):
    if self.isCsv():
      return self.createCsvOutput()

    zincDic = {}
    if self.defLibraries.get() and self.choicesLibraries.get() == ZINC and self.fromTranches.get():
      zincDic = self.getOutZincDic()

    outputSmallMolecules = SetOfSmallMolecules().create(outputPath=self._getPath(), suffix='SmallMols')
    for fnSmall in glob.glob(self._getExtraPath("*")):
      smallMolecule = SmallMolecule(smallMolFilename=fnSmall)
      smallMolecule.setMolName(os.path.splitext(os.path.basename(fnSmall))[0])
      if fnSmall in zincDic:
        smallMolecule._size = pwobj.String(zincDic[fnSmall][0])
        smallMolecule._logP = pwobj.String(zincDic[fnSmall][1])
        smallMolecule._reactivity = pwobj.String(zincDic[fnSmall][2])
        smallMolecule._purchasability = pwobj.String(zincDic[fnSmall][3])

      outputSmallMolecules.append(smallMolecule)

    outputSmallMolecules.updateMolClass()
    self._defineOutputs(outputSmallMolecules=outputSmallMolecules)


  ################# MAIN FUNCTIONS #####################

  def getPubChemUrls(self):
    rd.seed(self.pubChemSeed.get())
    response = requests.get(pubChemUrl)

    files = extractLinks(response.text, pubChemUrl)
    nChunks = min(self.nChunks.get(), len(files))
    urls = rd.sample(files, nChunks)
    return urls

  def getDownloadFiles(self, oDir, json=False):
    inFiles = []
    if self.defLibraries:
      libName = self.getEnumText('choicesLibraries')
      if libName == 'ZINC' and json:
        name, ext = self.getEnumText('choicesZINC'), '.smi'
        inFiles = [os.path.join(oDir, name + ext)]
      elif libName == 'ECBL':
        name, ext = self.getEnumText('choicesECBL'), '.sdf'
        inFiles = [os.path.join(oDir, name + ext)]
      elif libName == 'PubChem' or libName == 'ZINC' and not json:
        for file in os.listdir(oDir):
          inFiles.append(os.path.join(oDir, file))

    else:
      inFiles = splitFile(self.filePath.get(), n=self.numberOfThreads.get()-1, oDir=self._getTmpPath(), remove=False)
    return [os.path.abspath(inFile) for inFile in inFiles]

  def downloadSDFThread(self, ids, oDir, db='ZINC'):
    nt = self.numberOfThreads.get()
    if db == 'ZINC':
      oFileBase = os.path.join(oDir, 'ZINC_structures')
      nChunks = len(ids)//200 + 2
      idLists = makeSubsets(ids, nChunks, cloneItem=False)
      idLists = [(i, iList) for i, iList in enumerate(idLists)]
      runInParallel(downloadSDFZINCBatch, oFileBase, paramList=idLists, jobs=nt)
    else:
      runInParallel(downloadSDFPubChem, oDir, paramList=ids, jobs=nt)

  def formatMolecule(self, fnSmalls, oLists, it, make3d, nameKey, outDir, setOutName, multiInput, dirPerFile):
    for fnSmall in fnSmalls:
      wDir = os.path.join(outDir, getBaseName(fnSmall)) if dirPerFile else outDir
      if not os.path.exists(wDir):
        os.mkdir(wDir)

      inFormat = os.path.splitext(fnSmall)[1]
      if make3d or multiInput or inFormat in ['.mae', '.maegz'] or inFormat == '.smi':
        outFormat = os.path.splitext(fnSmall)[1][1:]
        if outFormat in ['smi', 'smiles'] or make3d:
          outFormat = DEFAULT_FORMAT

        args = f' -i "{fnSmall}" -of {outFormat} --outputDir {wDir} '
        if setOutName:
          outName = os.path.splitext(os.path.basename(fnSmall))[0]
          args += f'--outputName {outName} '

        if make3d:
          args += '--make3D '
        if nameKey:
          args += f'--nameKey {nameKey} '

        if self.useManager.get() == RDKIT and inFormat != '.mol2':
          # Formatting with RDKit
          Plugin.runScript(self, 'rdkit_IO.py', args, env=RDKIT_DIC, cwd=wDir, popen=True)

        elif self.useManager.get() == OPENBABEL or inFormat == '.mol2':
          # Formatting with OpenBabel
          Plugin.runScript(self, 'obabel_IO.py', args, env=OPENBABEL_DIC, cwd=wDir, popen=True)

        if make3d:
          self.downloadErrors(wDir)

      # No need of formatting, just copying
      else:
        copyFile(fnSmall, os.path.join(wDir, os.path.basename(fnSmall)))

  def getZINC20Range(self, oDir):
    sizeCodes, logPCodes, reactCodes, purchCodes = self.getZINC20Codes()

    phCodes = [c.strip() for c in self.repPH.get().split(',')]
    chargeCodes = [c.strip() for c in self.repCharge.get().split(',')]

    downTranches = [''.join(p) for p in product(sizeCodes, logPCodes, reactCodes, purchCodes, phCodes, chargeCodes)]
    allUrls = [f'https://files.docking.org/3D/{tranche[:2]}/{tranche[2:]}/{tranche}.xaa.sdf.gz' for tranche in downTranches]

    nt = self.numberOfThreads.get()
    gzFiles = runInParallel(downloadUrlFile, oDir, 2, paramList=allUrls, jobs=nt)
    gzFiles = [gzFile for gzFile in gzFiles if os.path.exists(gzFile)]
    sdfFiles = [gunzipFile(gzFile, remove=True) for gzFile in gzFiles]
    return sdfFiles

  #################### UTILS FUNCTIONS #################

  def downloadErrors(self, outDir):
    zIdErrors = []
    for errFile in glob.glob(os.path.join(outDir, 'errors3D_*')):
      errFile = os.path.join(outDir, errFile)
      with open(errFile) as f:
        zIdErrors += f.read().split('\n')[:-1]
      os.remove(errFile)

    if len(zIdErrors) > 0:
      self.downloadSDFThread(zIdErrors, outDir)

  def downloadJsonZINC(self, r, oDir):
    content, zIds = '', []
    for zjson in eval(r.content):
      jDic = json.loads(str(zjson).replace("'", '"'))
      content += f'{jDic["smiles"]} {jDic["zinc_id"]}\n'
      zIds.append(jDic['zinc_id'])

    inFile = self.getDownloadFiles(oDir, True)[0]
    open(inFile, 'w').write(content)
    return zIds

  def isLocalSingleFiles(self):
    '''Whether it is local multiple files (each a single molecule)
    '''
    return not self.defLibraries and not self.fromCsv.get() and self.singleFiles

  ################# CSV IMPORT #####################

  def isCsv(self):
    return not self.defLibraries.get() and self.fromCsv.get()

  def getCsvColumns(self):
    '''Columns of the csv, for the wizards'''
    try:
      return readCsvRows(self.csvFile.get())[0]
    except OSError:
      return []

  def getCsvCols(self):
    '''(molecule, name, protein, attributes) columns of the csv to read'''
    molCol = self.molColumn.get().strip() or ('smallMoleculeFile' if self.protSource.get() == NO_PROT else 'poseFile')
    attrCols = [c.strip() for c in self.attrColumns.get().split(',') if c.strip()] if self.importAttrs.get() else []
    return molCol, self.nameColumn.get().strip() or 'molName', self.protColumn.get().strip(), attrCols

  def getColumnErrors(self, header, molCol, nameCol, protCol, attrCols):
    '''Errors of the chosen columns and of the single protein, which leave the csv unreadable'''
    wanted = [molCol] + attrCols
    if self.protSource.get() == PROT_COLUMN:
      wanted.append(protCol)
    if nameCol != 'molName':
      wanted.append(nameCol)

    errors = [f'Column "{c}" not found in the csv. Columns found: {", ".join(header)}' for c in wanted
              if c not in header]
    if self.importAttrs.get() and not attrCols:
      errors.append('Select the columns to import as attributes, or deactivate the option')
    if self.protSource.get() == ONE_PROT and not os.path.isfile(absPath(self.protFile.get()) or ''):
      errors.append(f'Protein file not found: {self.protFile.get()}')
    return errors

  def getRowErrors(self, i, value, isFile, protein, molCol, protCol):
    '''Errors of one row of the csv: its molecule cell and the files it points at'''
    protSource, errors = self.protSource.get(), []
    if protSource != NO_PROT and not isFile:
      errors.append(f'Row {i}: "{value}" is not a structure file, and molecules with an associated protein are '
                    f'docked poses, which need coordinates')
    if not value:
      errors.append(f'Row {i}: empty "{molCol}" cell')
    if protSource == PROT_COLUMN and not protein:
      errors.append(f'Row {i}: empty "{protCol}" cell')

    return errors + [f'Row {i}: file not found: {path}' for path in (value if isFile else None, protein)
                     if path and not os.path.isfile(absPath(path))]

  def getCsvPlan(self):
    '''([{name, smiles, file, protein, attrs}], errors): what to import from each row of the csv. A cell is a
    structure file or else a SMILES depending on its extension. Repeated names get a suffix: name, name_1...'''
    header, rows = readCsvRows(self.csvFile.get())
    molCol, nameCol, protCol, attrCols = self.getCsvCols()
    errors = self.getColumnErrors(header, molCol, nameCol, protCol, attrCols)
    if errors:
      return [], errors

    protSource, plan, used = self.protSource.get(), [], set()
    for i, row in enumerate(rows, 1):
      value = row[molCol]
      isFile = os.path.splitext(value)[1][1:].lower() in self.supportedExt
      protein = {ONE_PROT: self.protFile.get(), PROT_COLUMN: row.get(protCol)}.get(protSource)
      errors += self.getRowErrors(i, value, isFile, protein, molCol, protCol)

      base = os.path.splitext(os.path.basename(value))[0] if isFile else f'{getBaseName(self.csvFile.get())}_{i}'
      name = uniqueName(re.sub(r'[\s/]+', '_', row.get(nameCol, '')) or base, used)
      plan.append({'name': name, 'smiles': None if isFile else value, 'file': absPath(value if isFile else None),
                   'protein': absPath(protein), 'attrs': {c: row[c] for c in attrCols}})
    return plan, errors

  def getCsvProteins(self, plan):
    '''{protein file: where it is copied}, each distinct protein once'''
    return {p: os.path.join(os.path.abspath(self._getExtraPath('proteins')), f'{i}_{os.path.basename(p)}')
            for i, p in enumerate(sorted({e['protein'] for e in plan if e['protein']}))}

  def importCsvStep(self):
    plan, _ = self.getCsvPlan()
    docked = self.protSource.get() != NO_PROT
    outDir, stageDir = os.path.abspath(self._getExtraPath()), os.path.abspath(self._getTmpPath('csvMols'))
    os.makedirs(stageDir, exist_ok=True)

    for protein, dest in self.getCsvProteins(plan).items():
      os.makedirs(os.path.dirname(dest), exist_ok=True)
      shutil.copyfile(protein, dest)

    # Docked poses are kept as they are, the rest are formatted: SMILES get their structure, files are converted
    staged = []
    for entry in plan:
      if entry['smiles']:
        stFile = os.path.join(stageDir, f'{entry["name"]}.smi')
        with open(stFile, 'w') as f:
          f.write(f'{entry["smiles"]} {entry["name"]}\n')
      else:
        stFile = os.path.join(outDir if docked else stageDir, entry['name'] + os.path.splitext(entry['file'])[1])
        shutil.copyfile(entry['file'], stFile)
      if not docked:
        staged.append(stFile)

    if staged:
      kwargs = {'make3d': self.make3d.get(), 'nameKey': False, 'outDir': outDir, 'setOutName': True,
                'multiInput': False, 'dirPerFile': False}
      performBatchThreading(self.formatMolecule, staged, max(self.numberOfThreads.get() - 1, 1),
                            cloneItem=False, **kwargs)

  def getCsvAttrTypes(self, plan):
    '''{imported column: whether every value it has is a number, so that it is stored as a number}'''
    columns = plan[0]['attrs'] if plan else []
    return {c: all(isNumber(e['attrs'][c]) for e in plan if e['attrs'][c]) for c in columns}

  @staticmethod
  def setCsvAttributes(mol, attrs, numeric):
    '''Store the values of the imported columns in a molecule, as numbers for the numeric ones'''
    for col, value in attrs.items():
      attr = pwobj.Float() if numeric[col] else pwobj.String()
      attr.set(float(value) if value and numeric[col] else value or None)
      setattr(mol, re.sub(r'\W+', '_', col), attr)
    return mol

  def createCsvOutput(self):
    plan, _ = self.getCsvPlan()
    docked, protSource, proteins = self.protSource.get() != NO_PROT, self.protSource.get(), self.getCsvProteins(plan)
    outFiles = {os.path.splitext(f)[0]: self._getExtraPath(f) for f in os.listdir(self._getExtraPath())
                if os.path.isfile(self._getExtraPath(f))}
    numeric = self.getCsvAttrTypes(plan)

    outputSmallMolecules = SetOfSmallMolecules().create(outputPath=self._getPath(), suffix='SmallMols')
    for entry in plan:
      if entry['name'] not in outFiles:
        print(f'Molecule {entry["name"]} could not be created, it is skipped')
        continue

      molFile = outFiles[entry['name']]
      smallMolecule = SmallMolecule(smallMolFilename=molFile, molName=entry['name'])
      if docked:
        smallMolecule.setPoseFile(molFile)
      if protSource == PROT_COLUMN:
        smallMolecule.setProteinFile(os.path.relpath(proteins[entry['protein']]))
      outputSmallMolecules.append(self.setCsvAttributes(smallMolecule, entry['attrs'], numeric))

    if docked and plan:
      outputSmallMolecules.setDocked()
      # The set needs a protein too (viewers and other protocols read it): the only one, or the first of the molecules
      outputSmallMolecules.setProteinFile(os.path.relpath(proteins[next(e['protein'] for e in plan)]))
    outputSmallMolecules.updateMolClass()
    self._defineOutputs(outputSmallMolecules=outputSmallMolecules)

  def getNameKey(self):
    nameKey = None
    if not self.singleFiles.get() and self.nameKey.get():
      nameKey = self.nameKey.get().strip()
    return nameKey

  def getOutZincDic(self):
    '''Reformats the directory structure in the extra dir to match the expected output, parsing first the tranches
    information for each output molecule as: {oFile: [size, logP, Reactivity, Purchasability]}
    '''
    zincDic = {}
    decodeDics = self.getDecodeZinc20Dics()
    for codeDir in os.listdir(self._getExtraPath()):
      code = codeDir.split('.')[0]
      for oFile in os.listdir(self._getExtraPath(codeDir)):
        zFile = self._getExtraPath(os.path.join(codeDir, oFile))
        oFile = self._getExtraPath(oFile)
        os.rename(zFile, oFile)
        zincDic[oFile] = self.decodeTranche(code, decodeDics)

      os.removedirs(self._getExtraPath(codeDir))
    return zincDic


############# VALIDATION FUNCTIONS ##################

  def _validate(self):
    errors = []
    if self.isCsv():
      if not os.path.isfile(self.csvFile.get() or ''):
        return [f'CSV file not found: {self.csvFile.get()}']
      errors = self.getCsvPlan()[1]
      return errors[:CSV_MAX_ERRORS] + [f'... and {len(errors) - CSV_MAX_ERRORS} more'] * (len(errors) > CSV_MAX_ERRORS)

    if not self.defLibraries:
      if not self.singleFiles.get():
        ext = os.path.splitext(self.filePath.get())[1][1:]
        if not ext in self.supportedExt:
          errors.append(f'Unknown input file format {ext}\n'
                        f'Recognized formats: {self.supportedExt}')
      else:
        for filename in glob.glob(os.path.join(self.filesPath.get(), self.filesPattern.get())):
          ext = os.path.splitext(filename)[1][1:]
          if not ext in self.supportedExt:
            errors.append(f'Unknown input file format {ext}\n'
                          f'Recognized formats: {self.supportedExt}')
            break

    else:
      if self.choicesLibraries.get() == ZINC and self.fromTranches.get():
        phCodes = set([c.strip() for c in self.repPH.get().split(',')])
        if phCodes.difference(set('RMHL')):
          errors.append('PH codes must be specified in comma separated and the only allowed values are: R,M,H,L')

        chargeCodes = set([c.strip() for c in self.repCharge.get().split(',')])
        if chargeCodes.difference(set('LMNOP')):
          errors.append('Charge codes must be specified in comma separated and the only allowed values are: L, M, N, O, P')

    return errors