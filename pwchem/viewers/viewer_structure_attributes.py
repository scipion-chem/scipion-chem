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

import os
import numpy as np
import matplotlib.pyplot as plt
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

from pyworkflow.protocol import params
from pyworkflow.viewer import View
from pwem.viewers import ChimeraAttributeViewer
from pwchem.protocols import ProtCalculateSASA, ProtSeqCalculateConservation
from pwchem.utils import MAX_ASA_TIEN2013
from pwchem.viewers.viewers_sequences import SequenceAliView

def plotSequenceAttribute(attrValues, attrName='Attribute', thres=None):
    attrValues = list(map(float, attrValues))
    maxY = max(attrValues)
    xs = np.arange(len(attrValues))

    fig = plt.figure()
    ax = fig.add_subplot(1, 1, 1)
    ax.bar(xs, attrValues)
    yloc = plt.MaxNLocator(10)
    ax.yaxis.set_major_locator(yloc)
    ax.set_ylim(0, maxY + maxY / 10)
    if thres:
        ax.axhline(y=thres, color='r', linestyle='-', linewidth=1)

    plt.xlabel("Sequence position")
    plt.ylabel("{} value".format(attrName))
    plt.title('{} values along sequence'.format(attrName))

    plt.show()

class SASATableView(View):
    """Window with a table of the relative SASA per residue, filterable by chain and by a relative SASA cutoff
    typed by the user (residues with relative SASA above the cutoff are shown)"""
    HEADERS = ['Chain', 'Residue', 'Name', 'SASA (A^2)', 'Relative SASA']

    def __init__(self, rows, title='Relative SASA', defaultCutoff=0.4):
        self.rows = rows
        win = tk.Toplevel()
        win.wm_title(title)
        self.win = win

        top = ttk.Frame(win, padding=6)
        top.grid(row=0, column=0, sticky='ew')
        chains = ['All'] + sorted({r[0] for r in rows})
        ttk.Label(top, text='Chain:').grid(row=0, column=0, padx=(0, 4))
        self.chainVar = tk.StringVar(value='All')
        chainBox = ttk.Combobox(top, textvariable=self.chainVar, values=chains, width=6, state='readonly')
        chainBox.grid(row=0, column=1, padx=(0, 12))
        chainBox.bind('<<ComboboxSelected>>', lambda e: self.applyFilter())

        ttk.Label(top, text='Relative SASA cutoff (>):').grid(row=0, column=2, padx=(0, 4))
        self.cutoffVar = tk.StringVar(value=str(defaultCutoff))
        entry = ttk.Entry(top, textvariable=self.cutoffVar, width=8)
        entry.grid(row=0, column=3, padx=(0, 6))
        entry.bind('<Return>', lambda e: self.applyFilter())
        ttk.Button(top, text='Filter', command=self.applyFilter).grid(row=0, column=4, padx=2)
        ttk.Button(top, text='Show all', command=self.showAll).grid(row=0, column=5, padx=2)
        ttk.Button(top, text='Save data', command=self.saveData).grid(row=0, column=6, padx=(12, 0))

        self.countVar = tk.StringVar()
        ttk.Label(win, textvariable=self.countVar, padding=(6, 0)).grid(row=1, column=0, sticky='w')

        self.tree = ttk.Treeview(win, columns=self.HEADERS, show='headings', height=20)
        for col in self.HEADERS:
            self.tree.heading(col, text=col, command=lambda c=col: self.sortBy(c))
            self.tree.column(col, width=110, anchor='center')
        ysb = ttk.Scrollbar(win, orient=tk.VERTICAL, command=self.tree.yview)
        self.tree.configure(yscroll=ysb.set)
        self.tree.grid(row=2, column=0, sticky='nsew')
        ysb.grid(row=2, column=1, sticky='ns')
        win.rowconfigure(2, weight=1)
        win.columnconfigure(0, weight=1)

        self.sortReverse = {}
        self.shown = []
        self.applyFilter()

    def getCutoff(self):
        text = self.cutoffVar.get().strip().replace(',', '.')
        if not text:
            return None
        try:
            return float(text)
        except ValueError:
            messagebox.showerror('Invalid cutoff', 'The cutoff must be a number (e.g. 0.4)', parent=self.win)
            return False

    def applyFilter(self):
        cutoff = self.getCutoff()
        if cutoff is False:
            return
        chain = self.chainVar.get()
        self.shown = [r for r in self.rows if (chain == 'All' or r[0] == chain) and
                      (cutoff is None or r[4] > cutoff)]
        self.refresh()

    def showAll(self):
        self.cutoffVar.set('')
        self.applyFilter()

    def refresh(self):
        self.tree.delete(*self.tree.get_children())
        for i, (ch, num, name, sasa, rel) in enumerate(self.shown):
            self.tree.insert('', 'end', values=(ch, num, name, '{:.2f}'.format(sasa), '{:.3f}'.format(rel)),
                             tags=('odd' if i % 2 else 'even',))
        self.tree.tag_configure('even', background='white')
        self.tree.tag_configure('odd', background='light grey')
        self.countVar.set('{} of {} residues shown'.format(len(self.shown), len(self.rows)))

    def sortBy(self, col):
        idx = self.HEADERS.index(col)
        self.sortReverse[col] = not self.sortReverse.get(col, True)
        self.shown.sort(key=lambda r: r[idx], reverse=self.sortReverse[col])
        self.refresh()

    def saveData(self):
        fn = filedialog.asksaveasfilename(parent=self.win, defaultextension='.csv', title='Save table')
        if fn:
            with open(fn, 'w') as f:
                f.write(','.join(self.HEADERS) + '\n')
                for ch, num, name, sasa, rel in self.shown:
                    f.write('{},{},{},{:.4f},{:.4f}\n'.format(ch, num, name, sasa, rel))

class ConservationViewer(ChimeraAttributeViewer):
    """ Viewer for attribute conservation of an AtomStruct.
      Includes visualization in chimera and in histograms"""
    _targets = [ProtSeqCalculateConservation]
    _label = 'Sequence conservation analysis viewer'

    def __init__(self, **kwargs):
        super().__init__(**kwargs)

    def _defineParams(self, form):
        form.addSection(label='Visualization of sequence conservation')
        form.addParam('viewSequence', params.LabelParam, label='View sequence: ',
                       help='View output sequence')
        form.addParam('viewConservation', params.LabelParam,
                      label='Display conservation over sequence: ',
                      help='Display a graph witht the values of the selected attribute over the sequence.')

        if hasattr(self.protocol, 'inputAS') and getattr(self.protocol, 'inputAS').get():
            super()._defineParams(form)
            # Overwrite defaults
            from pwem.wizards.wizard import ColorScaleWizardBase
            group = form.addGroup('Color settings')
            ColorScaleWizardBase.defineColorScaleParams(group, defaultLowest=0, defaultHighest=1, defaultIntervals=21,
                                                        defaultColorMap='RdBu_r')

    def _getVisualizeDict(self):
        visDic = {'viewSequence': self._showSequence, 'viewConservation': self._showConservation}
        if hasattr(self.protocol, 'inputAS') and getattr(self.protocol, 'inputAS').get():
            visDic.update(super()._getVisualizeDict())
        return visDic

    def _showSequence(self, paramName=None):
        obj = self.protocol.outputSequence
        outPath = os.path.abspath(self.protocol._getExtraPath('viewSequences_{}.fasta'.
                                                              format(obj.getId())))
        obj.exportToFile(outPath)
        return [SequenceAliView([outPath], cwd=self.protocol._getExtraPath())]

    def _showConservation(self, paramName=None):
        prot = self.protocol
        attrValues = list(prot.getConsDic().values())
        plotSequenceAttribute(attrValues, attrName=prot.getEnumText('method'))



class SASAStructureViewer(ChimeraAttributeViewer):
    """ Viewer for attribute SASA of an AtomStruct.
      Includes structure visualization in chimera and in histograms or accesibility sequence regions"""
    _targets = [ProtCalculateSASA]
    _label = 'Accesibility viewer'

    def __init__(self, **kwargs):
        super().__init__(**kwargs)

    def _defineParams(self, form):
        if hasattr(self.protocol, 'outputSequence'):
            form.addSection(label='Visualization of sequence SASA')
            form.addParam('viewSequence', params.LabelParam, label='View sequence: ',
                        help='View output sequence')
            form.addParam('viewSASA', params.LabelParam,
                        label='Display SASA over sequence: ',
                        help='Display a graph witht the values of the selected attribute over the sequence.')

        if hasattr(self.protocol, 'outputAtomStruct'):
            super()._defineParams(form)
            group = form.addGroup('Relative SASA table')
            group.addParam('viewSASATable', params.LabelParam, label='Display relative SASA table: ',
                           help='Table with the relative SASA of each residue (residue SASA / maximum residue SASA, '
                                'Tien et al. 2013), that can be filtered by chain and by a relative SASA cutoff.')
            self._defineColorScale(form)

    def _getVisualizeDict(self):
        visDic = {}
        if hasattr(self.protocol, 'outputSequence'):
            visDic = {'viewSequence': self._showSequenceAttrs, 'viewSASA': self._showSASA}
        if hasattr(self.protocol, 'outputAtomStruct'):
            visDic.update(super()._getVisualizeDict())
            visDic['viewSASATable'] = self._showSASATable
        return visDic

    def _showSASATable(self, paramName=None):
        prot = self.protocol
        cutoff = prot.sasaCutoff.get() if prot.applyCutoff.get() else 0.4
        return [SASATableView(prot.getRelSASARows(), title='Relative SASA - {}'.format(prot.getObjLabel()),
                              defaultCutoff=cutoff)]

    def _defineColorScale(self, form):
        from pwem.wizards.wizard import ColorScaleWizardBase

        group = form.addGroup('Color settings')

        ColorScaleWizardBase.defineColorScaleParams(
            group,
            defaultLowest=0,
            defaultHighest=200,
            defaultIntervals=21,
            defaultColorMap='RdBu'
        )

    def _showSequenceAttrs(self, paramName=None):
        obj = self.protocol.outputSequence
        outPath = os.path.abspath(self.protocol._getExtraPath('viewSequences_{}.fasta'.
                                                              format(obj.getId())))
        obj.exportToFile(outPath)
        return [SequenceAliView([outPath], cwd=self.protocol._getExtraPath())]

    def _showSASA(self, paramName=None):
        prot = self.protocol
        attrDic = prot.outputSequence.getAttributesDic()
        plotSequenceAttribute(attrDic['SASA'], attrName='SASA')