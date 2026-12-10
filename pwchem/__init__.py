# **************************************************************************
# *
# * Authors:     Carlos Oscar Sorzano (coss@cnb.csic.es)
# *              Daniel Del Hoyo Gomez (ddelhoyo@cnb.csic.es)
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
This package contains the protocols for
manipulation of atomic struct objects
"""

# General imports
import os, subprocess, site
from subprocess import run

# Scipion core imports
from pyworkflow import VarTypes
import pyworkflow.utils as pwutils
from pyworkflow.tests import DataSet
from scipion.install.funcs import InstallHelper
import pwem

# Plugin imports
from .bibtex import _bibtexStr
from .constants import *
from . import version

_logo = 'pwchem_logo.png'
__version__ = version.__version__

class Plugin(pwem.Plugin):
    @classmethod
    def defineBinaries(cls, env):
        cls.addNetworkX(env)
        cls.addRDKitPackage(env)
        cls.addOpenbabelPackage(env)
        cls.addMGLToolsPackage(env)
        cls.addJChemPaintPackage(env)
        cls.addAliViewPackage(env)
        cls.addVMDPackage(env)
        cls.addMDTrajPackage(env)
        cls.addDEAPPackage(env)
        cls.addRanxPackage(env)

        cls.addSCORCHenv(env)
        cls.addPoseBustersPackage(env)
        cls.addCocadaPackage(env)
        cls.addRNASeqPackage(env)
        cls.addCufflinksPackage(env)
        cls.addArribaPackage(env)
        cls.addPVACtoolsPackage(env)

    @classmethod
    def _defineVariables(cls):
        # Package home directories
        cls._defineEmVar(RDKIT_DIC['home'], cls.getEnvName(RDKIT_DIC))
        cls._defineEmVar(MGL_DIC['home'], cls.getEnvName(MGL_DIC))
        cls._defineEmVar(JCHEM_DIC['home'], cls.getEnvName(JCHEM_DIC))
        cls._defineEmVar(ALIVIEW_DIC['home'], cls.getEnvName(ALIVIEW_DIC))
        cls._defineEmVar(VMD_DIC['home'], cls.getEnvName(VMD_DIC))
        cls._defineEmVar(OPENBABEL_DIC['home'], cls.getEnvName(OPENBABEL_DIC))
        cls._defineEmVar(SHAPEIT_DIC['home'], cls.getEnvName(SHAPEIT_DIC))
        cls._defineEmVar(POSEB_DIC['home'], cls.getEnvName(POSEB_DIC))
        cls._defineEmVar(SCORCH2_DIC['home'], cls.getEnvName(SCORCH2_DIC))
        cls._defineEmVar(RNASEQ_DIC['home'], cls.getEnvName(RNASEQ_DIC))
        cls._defineEmVar(CUFFLINKS_DIC['home'], cls.getEnvName(CUFFLINKS_DIC))
        cls._defineEmVar(ARRIBA_DIC['home'], cls.getEnvName(ARRIBA_DIC))
        cls._defineEmVar(PVACTOOLS_DIC['home'], cls.getEnvName(PVACTOOLS_DIC))
        cls._defineEmVar(COCADA_DIC['home'], cls.getEnvName(COCADA_DIC))

        # Common enviroments
        cls._defineVar('RDKIT_ENV_ACTIVATION', cls.getEnvActivationCommand(RDKIT_DIC))
        cls._defineVar('BIOCONDA_ENV_ACTIVATION', cls.getEnvActivationCommand(BIOCONDA_DIC))
        cls._defineVar('OPENABEL_ENV_ACTIVATION', cls.getEnvActivationCommand(OPENBABEL_DIC))
        cls._defineVar(MAX_MOLS_SET, 1000000, var_type=VarTypes.INTEGER,
                                     description='Maximum size for a SetOfSmallMolecules with 1 file per molecule to avoid memory '
                                                             'and IO overuse')


########################### ENVIROMENT MANIPULATION COMMON FUNCTIONS ###########################
    @classmethod
    def getEnvName(cls, packageDictionary):
        """ This function returns the name of the conda environment for a given package. """
        return '{}-{}'.format(packageDictionary['name'], packageDictionary['version'])

    @classmethod
    def getEnvActivationCommand(cls, packageDictionary, condaHook=True):
        """ This function returns the conda enviroment activation command for a given package. """
        return '{}conda activate {}'.format(cls.getCondaActivationCmd() if condaHook else '', cls.getEnvName(packageDictionary))

    @classmethod
    def getEnvPath(cls, packageDictionary=None, innerPath=None):
        """ This function returns the root path for the env given it's dictionary. """
        # Command to extract the base path
        condaCmd = f'{cls.getCondaActivationCmd()} conda activate && echo $CONDA_PREFIX'

        # Getting the base path
        basePath = subprocess.run(condaCmd, shell=True, stdout=subprocess.PIPE).stdout.strip().decode('utf-8')

        # Getting env base path
        envBasePath = os.path.join(basePath, 'envs', cls.getEnvName(packageDictionary)) if packageDictionary else basePath

        # Returning env path
        return os.path.join(envBasePath, innerPath) if innerPath else envBasePath

######################## PACKAGES #########################
    @classmethod
    def addNetworkX(cls, env, default=True):
        # Instantiating install helper
        installer = InstallHelper(NETWORKX_DIC['name'], packageHome=cls.getVar(NETWORKX_DIC['home']),
                                  packageVersion=NETWORKX_DIC['version'])

        # Installing package
        installer.addCommand(f'conda install -y conda-forge::networkx={NETWORKX_DIC["version"]} '
                             f'conda-forge::python-louvain=0.16 "numpy<2"') \
            .addPackage(env, dependencies=['conda'], default=default)

    @classmethod
    def addRDKitPackage(cls, env, default=True):
        # Instantiating install helper
        installer = InstallHelper(RDKIT_DIC['name'], packageHome=cls.getVar(RDKIT_DIC['home']), packageVersion=RDKIT_DIC['version'])

        # Defining env path
        env_path = os.environ.get('PATH', "")  # keep path since conda likely in there

        # Installing package
        rdkitEnvName = cls.getEnvName(RDKIT_DIC)
        installer.addCommand(f'conda create -c conda-forge --name {rdkitEnvName} '
                             f'{RDKIT_DIC["name"]}={RDKIT_DIC["version"]} oddt=0.7 python=3.10 spyrmsd -y', 'RDKIT_ENV_CREATED')\
            .addCommand(f'{cls.getEnvActivationCommand(RDKIT_DIC) } && conda install conda-forge::scikit-learn-extra '
                        f'"setuptools<70" -y', 'SKLEARN_INSTALLED')\
            .addCommand('mkdir -p oddtModels', 'ODTMODELS_CREATED')\
            .addPackage(env, dependencies=['conda'], default=default, vars={'PATH': env_path} if env_path else None)


    @classmethod
    def addMGLToolsPackage(cls, env, default=True):
        # Instantiating install helper
        installer = InstallHelper(MGL_DIC['name'], packageHome=cls.getVar(MGL_DIC['home']), packageVersion=MGL_DIC['version'])

        mglEnvName, mglHome = cls.getEnvName(MGL_DIC), cls.getVar(MGL_DIC['home'])
        installer.addCommand(
            f'conda create -y -n {mglEnvName} -c conda-forge -c bioconda mgltools={MGL_DIC["version"]} && '
            f'{cls.getEnvActivationCommand(MGL_DIC)} && '
            f'rm -rf {mglHome} && ln -s $CONDA_PREFIX {mglHome}',
            'MGLTOOLS_SYMLINK_CREATED'
        ).addPackage(env, dependencies=['conda'], default=default)

    @classmethod
    def addJChemPaintPackage(cls, env, default=True):
        # Instantiating install helper
        installer = InstallHelper(JCHEM_DIC['name'], packageHome=cls.getVar(JCHEM_DIC['home']), packageVersion=JCHEM_DIC['version'])

        # Defining filename to download
        jchem_file = f"jchempaint-{JCHEM_DIC['version']}.jar"

        installer.getExtraFile(f"https://sourceforge.net/projects/cdk/files/JChemPaint/{JCHEM_DIC['version']}/{jchem_file}/download", 'JCHEM_DOWNLOADED', fileName=jchem_file)\
            .addCommand(f'chmod +x {jchem_file}', 'JCHEM_INSTALLED')\
            .addPackage(env, dependencies=['wget'], default=default)

    @classmethod
    def addOpenbabelPackage(cls, env, default=True):
        # Instantiating openbabel install helper
        openbabelInstaller = InstallHelper(OPENBABEL_DIC['name'], packageHome=cls.getVar(OPENBABEL_DIC['home']),
                                                                             packageVersion=OPENBABEL_DIC['version'])

        # Generating installation commands
        obEnvName = cls.getEnvName(OPENBABEL_DIC)
        openbabelInstaller.addCommand(f'conda create -y -c conda-forge --name {obEnvName} python=3.11 '
                                      f'openbabel={OPENBABEL_DIC["version"]} pymol-open-source')\
            .addCondaPackages(['swig', 'plip', 'pdbfixer'], channel='conda-forge')\
            .addCondaPackages(['clustalo', 'pip=25'], channel='bioconda', targetName='CLUSTALO_INSTALLED') \
            .addCommand(f'{cls.getEnvActivationCommand(OPENBABEL_DIC)} && '
                        f'git clone https://github.com/mqcomplab/bitbirch.git && cd bitbirch && pip install -e .',
                        'BITBIRCH_INSTALLED')\
            .addPackage(env, dependencies=['git', 'conda', 'cmake', 'make', 'pip'], default=default)


        # # Instantiating shape it install helper
        binariesDirectory = SHAPEIT_DIC['name']
        shapeItInstaller = InstallHelper(SHAPEIT_DIC['name'], packageHome=cls.getVar(SHAPEIT_DIC['home']),
                                                                         packageVersion=SHAPEIT_DIC['version'])

        # Installing package
        shapeHome = cls.getProgramHome(SHAPEIT_DIC)
        shapeItInstaller.getCloneCommand(cls.getShapeItGithub(), binaryFolderName=binariesDirectory) \
            .addCommand(f'cd {binariesDirectory} && mkdir build && cd build && '
                                    f'{cls.getEnvActivationCommand(OPENBABEL_DIC)} && '
                                    f'cmake -DCMAKE_INSTALL_PREFIX={shapeHome} -DOPENBABEL3_INCLUDE_DIR=$CONDA_PREFIX/include/openbabel3 '
                                    f'-DOPENBABEL3_LIBRARIES=$CONDA_PREFIX/lib/libopenbabel.so .. && '
                                    f'make && make install', 'MAKEFILES_BUILT') \
            .addCommand(f'cp {binariesDirectory}/build/shape-it bin/shape-it', 'BIN_ENABLED') \
            .addPackage(env, dependencies=['git', 'conda', 'cmake', 'make'], default=default)

    @classmethod
    def addAliViewPackage(cls, env, default=True):
        # Instantiating install helper
        installer = InstallHelper(ALIVIEW_DIC['name'], packageHome=cls.getVar(ALIVIEW_DIC['home']), packageVersion=ALIVIEW_DIC['version'])

        # Defining filename
        file_name = cls.getDefTar(ALIVIEW_DIC)

        # Installing package
        installer.getExtraFile(cls.getAliviewUrl(), 'ALIVIEW_DOWNLOADED', fileName=file_name)\
            .addCommand(f'tar -xf {file_name} && rm {file_name}', 'ALIVIEW_EXTRACTED')\
            .addCommand(f"conda create --name {BIOCONDA_DIC['name']}-{BIOCONDA_DIC['version']} --file {cls.getEnvSpecsPath('bioconda')} -y", 'BIOCONDA_ENV_CREATED')\
            .addPackage(env, dependencies=['wget', 'conda'], default=default)

    @classmethod
    def addVMDPackage(cls, env, default=True):
        # Instantiating install helper
        installer = InstallHelper(VMD_DIC['name'], packageHome=cls.getVar(VMD_DIC['home']), packageVersion=VMD_DIC['version'])

        installer.getCondaEnvCommand().addCondaPackages(['vmd'], channel='conda-forge')\
            .addPackage(env, dependencies=['conda'], default=default)

    @classmethod
    def addMDTrajPackage(cls, env, default=True):
        # Instantiating install helper
        installer = InstallHelper(MDTRAJ_DIC['name'], packageHome=cls.getVar(MDTRAJ_DIC['home']), packageVersion=MDTRAJ_DIC['version'])

        installer.getCondaEnvCommand().addCondaPackages(['mdtraj', 'matplotlib', 'acpype'], channel='conda-forge') \
            .addCondaPackages(['prolif', 'ipython'], channel='conda-forge', targetName='PROLIF_INSTALLED') \
            .addCondaPackages(['scipy', 'scikit-learn=1.7', 'numba', 'progressbar2', 'prettytable'],
                              channel='conda-forge', targetName='TTCLUST_INSTALLED') \
            .addPackage(env, dependencies=['conda'], default=default)

    @classmethod
    def addDEAPPackage(cls, env, default=True):
        # Instantiating install helper
        installer = InstallHelper(DEAP_DIC['name'], packageHome=cls.getVar(DEAP_DIC['home']),
                                                            packageVersion=DEAP_DIC['version'])
        pythonPath = os.path.join(site.getsitepackages()[0], 'grape')
        installer.addCommand(f'{cls.getCondaActivationCmd()}conda activate scipion3 && conda install conda-forge::deap -y')\
            .addCommand('git clone https://github.com/bdsul/grape.git') \
            .addCommand(f'mv grape {pythonPath}') \
            .addPackage(env, dependencies=['conda', 'git'], default=default)

    @classmethod
    def addRanxPackage(cls, env, default=True):
        # Instantiating install helper
        installer = InstallHelper(RANX_DIC['name'], packageHome=cls.getVar(RANX_DIC['home']),
                                                            packageVersion=RANX_DIC['version'])

        installer.getCondaEnvCommand(RANX_DIC['name'], binaryVersion=RANX_DIC['version'], pythonVersion='3.10').\
            addCommand(f'{cls.getEnvActivationCommand(RANX_DIC)} && pip install ranx', 'RANKX_INSTALLED') \
            .addPackage(env, dependencies=['conda', 'pip'], default=default)

    @classmethod
    def addPoseBustersPackage(cls, env, default=True):
        installer = InstallHelper(
            POSEB_DIC['name'],
            packageHome=cls.getVar(POSEB_DIC['home']),
            packageVersion=POSEB_DIC['version']
        )

        installer.addCommand(
            f"{cls.getEnvActivationCommand(SCORCH2_DIC)} && "
            "git clone --branch v0.6.3 --depth 1 https://github.com/maabuu/posebusters.git && "
            "pip install --editable ./posebusters ",
            "POSEBUSTERS_INSTALLED"
        )

        installer.addPackage(env, dependencies=['pip', 'git'], default=default)

    @classmethod
    def addSCORCHenv(cls, env, default=True):
        # Instantiating install helper
        installer = InstallHelper(SCORCH2_DIC['name'],
                                  packageHome=cls.getVar(SCORCH2_DIC['home']),
                                  packageVersion=SCORCH2_DIC['version'])

        # Create the environment with mamba/conda
        scorchEnvName = cls.getEnvName(SCORCH2_DIC)
        installer.addCommand(
            f"conda create -n {scorchEnvName} "
            "python=3.10 numpy pandas scipy matplotlib-base seaborn scikit-learn tqdm "
            "optuna dask xgboost rdkit openbabel sqlalchemy joblib pycairo rlpycairo "
            "fonttools contourpy pyparsing python-dateutil pytz packaging typing-extensions "
            "freetype-py reportlab shap pip -c conda-forge -y",
            'SCORCH2_ENV_CREATED'
        )

        installer.addCommand(
            f"{cls.getEnvActivationCommand(SCORCH2_DIC)} && mkdir -p scorchModels",
            'SCORCH_MODELS_FOLDER_CREATED'
        )

        # download and extract models from Zenodo
        modelUrl = "https://zenodo.org/records/17335679/files/SCORCH2_models.xz?download=1"
        installer.addCommand(
            f"{cls.getEnvActivationCommand(SCORCH2_DIC)} && "
            "cd scorchModels && "
            f"wget -O SCORCH2_models.xz {modelUrl} && "
            "xz -d SCORCH2_models.xz && "
            "tar -xf SCORCH2_models && "
            "[ -f models/sc2_ps.xgb ] && [ -f models/sc2_pb.xgb ] && "
            "[ -f models/sc2_ps_scaler ] && [ -f models/sc2_pb_scaler ] && "
            "echo '? SCORCH2 models successfully downloaded and placed in scorchModels/models/'",
            'SCORCH_MODELS_DOWNLOADED'
        )

        installer.addCommand(
            f"{cls.getEnvActivationCommand(SCORCH2_DIC)} && "
            "git clone https://github.com/LinCompbio/SCORCH2.git",
            'SCORCH2_REPO_CLONED'
        )

        installer.addPackage(env, dependencies=['mamba', 'conda'], default=default)

    @classmethod
    def addRNASeqPackage(cls, env, default=True):
        installer = InstallHelper(
            RNASEQ_DIC['name'],
            packageHome=cls.getVar(RNASEQ_DIC['home']),
            packageVersion=RNASEQ_DIC['version']
        )

        rnaseqEnvName = cls.getEnvName(RNASEQ_DIC)

        installer.addCommand(
            f'conda create -y -n {rnaseqEnvName} '
            f'-c conda-forge -c bioconda '
            f'fastqc={FASTQC_DIC["version"]} '
            f'fastp={FASTP_DIC["version"]} '
            f'star={STAR_DIC["version"]} '
            f'hisat2={HISAT2_DIC["version"]} '
            f'samtools={SAMTOOLS_DIC["version"]} '
            f'picard={PICARD_DIC["version"]} '
            f'gatk4={GATK_DIC["version"]} '
            f'igv={IGV_DIC["version"]} '
            f'igvtools={IGVTOOLS_DIC["version"]} '
            f'ncbi-datasets-cli={NCBI_DATASETS_DIC["version"]}',
            'RNASEQ_ENV_CREATED'
        ).addCommand(
            f'conda install -y -n {rnaseqEnvName} '
            f'-c conda-forge -c bioconda '
            f'bcftools={BCFTOOLS_DIC["version"]}',
            'RNASEQ_BCFTOOLS_INSTALLED'
        ).addCommand(
            f'conda install -y -n {rnaseqEnvName} '
            f'-c conda-forge -c bioconda '
            f'ensembl-vep={VEP_DIC["version"]}',
            'RNASEQ_VARIANT_ANNOTATION_TOOLS_INSTALLED'
        ).addPackage(
            env,
            dependencies=['conda'],
            default=default
        )

    @classmethod
    def addCufflinksPackage(cls, env, default=True):
        installer = InstallHelper(
            CUFFLINKS_DIC['name'],
            packageHome=cls.getVar(CUFFLINKS_DIC['home']),
            packageVersion=CUFFLINKS_DIC['version']
        )

        installer.addCommand(
            f'conda create -y -n cufflinks-{CUFFLINKS_DIC["version"]} '
            f'-c conda-forge -c bioconda '
            f'python=3.6 '
            f'cufflinks={CUFFLINKS_DIC["version"]}',
            'CUFFLINKS_ENV_CREATED'
        ).addPackage(
            env,
            dependencies=['conda'],
            default=default
        )

    @classmethod
    def addArribaPackage(cls, env, default=True):
        # Arriba cannot be solved together with the RNA-seq environment
        # (zlib/openssl pins), so it has its own environment.
        installer = InstallHelper(
            ARRIBA_DIC['name'],
            packageHome=cls.getVar(ARRIBA_DIC['home']),
            packageVersion=ARRIBA_DIC['version']
        )

        installer.addCommand(
            f'conda create -y -n {cls.getEnvName(ARRIBA_DIC)} '
            f'-c conda-forge -c bioconda '
            f'arriba={ARRIBA_DIC["version"]} samtools={SAMTOOLS_DIC["version"]}',
            'ARRIBA_ENV_CREATED'
        ).addPackage(
            env,
            dependencies=['conda'],
            default=default
        )

    @classmethod
    def addPVACtoolsPackage(cls, env, default=True):
        # pVACtools brings TensorFlow/MHCflurry (~9 GB) and is kept apart from
        # the RNA-seq tools. VEP itself runs in the RNA-seq environment with the
        # Frameshift and Wildtype plugins installed by pvacseq.
        installer = InstallHelper(
            PVACTOOLS_DIC['name'],
            packageHome=cls.getVar(PVACTOOLS_DIC['home']),
            packageVersion=PVACTOOLS_DIC['version']
        )

        installer.addCommand(
            f'conda create -y -n {cls.getEnvName(PVACTOOLS_DIC)} '
            f'-c conda-forge -c bioconda '
            f'pvactools={PVACTOOLS_DIC["version"]}',
            'PVACTOOLS_ENV_CREATED'
        ).addPackage(
            env,
            dependencies=['conda'],
            default=default
        )

    @classmethod
    def addCocadaPackage(cls, env, default=True):
        # Instantiating install helper
        installer = InstallHelper(COCADA_DIC['name'], packageHome=cls.getVar(COCADA_DIC['home']),
                                                            packageVersion=COCADA_DIC['version'])

        # COCADA requires numpy>=2.0.1 and psutil>=6.0.0, so it needs its own conda env
        zipName = f"COCaDA-{COCADA_DIC['version']}.zip"
        installer.getExtraFile(f"https://github.com/LBS-UFMG/COCaDA/archive/refs/tags/v{COCADA_DIC['version']}.zip",
                               'COCADA_DOWNLOADED', fileName=zipName)\
            .addCommand(f'unzip -o {zipName} && rm {zipName}', 'COCADA_EXTRACTED')\
            .getCondaEnvCommand(pythonVersion='3.11', requirementList=["'numpy>=2.0.1'", "'psutil>=6.0.0'"])\
            .addPackage(env, dependencies=['wget', 'conda', 'unzip'], default=default)

    ##################### RUN CALLS ######################
    @classmethod
    def runScript(cls, protocol, scriptName, args, env, cwd=None, popen=False, wait=True,
                  scriptDir=None, pyStr='python', gpuIdx=None):
        """ Run a script from a given protocol using a specific environment """
        scriptName = cls.getScriptsDir(scriptName) if scriptDir == None else os.path.join(scriptDir, scriptName)
        gpuStr = f'CUDA_VISIBLE_DEVICES={gpuIdx}' if gpuIdx else ''
        fullProgram = '%s && %s %s %s' % (cls.getEnvActivationCommand(env), gpuStr, pyStr, scriptName)

        if not popen:
            protocol.runJob(fullProgram, args, env=cls.getEnviron(), cwd=cwd)
        else:
            if wait:
                subprocess.check_call(f'{fullProgram} {args}', cwd=cwd, shell=True)
            else:
                subprocess.Popen(f'{fullProgram} {args}', cwd=cwd, shell=True)

    @classmethod
    def runCondaCommand(cls, protocol, args, condaDic, program, cwd=None, popen=False,
                        silent=True, retOut=False, gpuIdx=None):
        """ General function to run conda commands """
        result = None
        gpuStr = f'CUDA_VISIBLE_DEVICES={gpuIdx}' if gpuIdx else ''
        fullProgram = f'{cls.getEnvActivationCommand(condaDic)} && {gpuStr} {program} '
        if not popen and not retOut:
            protocol.runJob(fullProgram, args, env=cls.getEnviron(), cwd=cwd, numberOfThreads=1)
        else:
            if not retOut:
                kwargs = {}
                if silent:
                    kwargs = {"stdout": subprocess.DEVNULL, "stderr": subprocess.DEVNULL}
                run(fullProgram + args, env=cls.getEnviron(), cwd=cwd, shell=True, **kwargs)
            else:
                result = subprocess.check_output(fullProgram + args, cwd=cwd, shell=True, text=True)
        return result

    @classmethod
    def runShapeIt(cls, protocol, args, cwd=None):
        """ Run shapeit command from a given protocol (it must be run from the shape-it dir, where the lib file is) """
        binFile = os.path.join(cls.getProgramHome(SHAPEIT_DIC), 'bin/shape-it')
        protocol.runJob(binFile, args, env=cls.getEnviron(), cwd=cwd)

    @classmethod
    def runJChemPaint(cls, protocol, cwd=None):
        """ Run jchempaint command from a given protocol. """
        protocol.runJob('java -jar {}'.format(cls.getProgramHome(JCHEM_DIC, 'jchempaint-{}.jar'.format(JCHEM_DIC['version']))), arguments='', env=cls.getEnviron(), cwd=cwd)

    @classmethod
    def runOPENBABEL(cls, protocol, program="obabel ", args=None, cwd=None, popen=False, silent=True):
        """ Run openbabel command from a given protocol. """
        cls.runCondaCommand(protocol, args, OPENBABEL_DIC, program, cwd, popen, silent)

    @classmethod
    def runACPYPE(cls, protocol, program='acpype', args=None, cwd=None, popen=False, silent=True):
        """ Run ACPYPE command from a given protocol. """
        cls.runCondaCommand(protocol, args, MDTRAJ_DIC, program, cwd, popen, silent)

    @classmethod
    def runCocada(cls, protocol, args, cwd=None):
        """ Run COCADA (cocada.py) from a given protocol. Must be run from the COCADA source
        directory, since it imports its own src package relative to the working directory. """
        cocadaDir = cls.getProgramHome(COCADA_DIC, f"COCaDA-{COCADA_DIC['version']}")
        cls.runCondaCommand(protocol, args, COCADA_DIC, 'python cocada.py', cwd=cwd or cocadaDir)

    @classmethod
    def runPLIP(cls, args, cwd=None):
        """ Run PLIP command from a given protocol. """
        fullProgram = '%s && %s ' % (cls.getEnvActivationCommand(OPENBABEL_DIC), 'plip')
        run(fullProgram + args, env=cls.getEnviron(), cwd=cwd, shell=True)

    @classmethod
    def runMSMS(cls, structModel):
        """ Run MSMS command from a given protocol. """
        from Bio.PDB.ResidueDepth import get_surface
        msmsPath = cls.getProgramHome(MGL_DIC, 'MGLToolsPckgs/binaries/msms')
        structSurface = get_surface(structModel, MSMS=msmsPath)
        return structSurface

##################### UTILS ###########################
    @classmethod
    def getPluginHome(cls, path=""):
        import pwchem
        fnDir = os.path.split(pwchem.__file__)[0]
        return os.path.join(fnDir, path)

    # Default version paths
    @classmethod
    def getDefPath(cls, programDic, path=''):
        return os.path.join(pwem.Config.EM_ROOT, '{}-{}'.format(programDic['name'], programDic['version']), path)

    # In use paths
    @classmethod
    def getProgramHome(cls, programDic, path=''):
        return os.path.join(cls.getVar(programDic['home']), path)

    @classmethod
    def getScriptsDir(cls, scriptName):
        return cls.getPluginHome('scripts/%s' % scriptName)

    @classmethod
    def getEnvSpecsPath(cls, env):
        envFile = '/{}_env_spec.txt'.format(env) if env else ''
        return cls.getPluginHome('envs%s' % envFile)

    @classmethod
    def getMGLEnviron(cls):
        """ Create the needed environment for MGL Tools programs. """
        environ = pwutils.Environ(os.environ)
        pos = pwutils.Environ.BEGIN
        environ.update({
            'PATH': cls.getProgramHome(programDic=MGL_DIC, path='bin')
        }, position=pos)
        return environ

    @classmethod
    def getODDTModelsPath(cls, path=''):
        oddtModelsDir = os.path.abspath(os.path.join(cls.getVar(RDKIT_DIC['home']), 'oddtModels'))
        if not os.path.exists(oddtModelsDir):
            os.mkdir(oddtModelsDir)
        return os.path.join(oddtModelsDir, path)

    @classmethod
    def getDefTar(cls, programDic, ext='tgz'):
        return os.path.join(cls.getDefPath(programDic), '{}-{}.{}'.format(programDic['name'], programDic['version'], ext))

    @classmethod
    def getAliviewUrl(cls, version='1.28'):
        return f'http://www.ormbunkar.se/aliview/downloads/linux/linux-versions-all/linux-version-{version}/aliview.tgz'

    @classmethod
    def getShapeItGithub(cls):
        return 'https://github.com/rdkit/shape-it'

DataSet(name='smallMolecules', folder='smallMolecules',
                    files={
                        'mix': 'mix/',
                        'mol2': 'mol2/',
                        'pdb': 'pdb/',
                        'sdf': 'sdf/',
                        'smi': 'smi/'})
