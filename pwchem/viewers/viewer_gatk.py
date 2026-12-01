# ***************************************************************************
# * GATK processing viewer. GNU GPL version 3 or later.
# ***************************************************************************
import os

from pyworkflow.protocol.params import LabelParam
from pyworkflow.viewer import DESKTOP_TKINTER, ProtocolViewer, TextView
from pwem.viewers import TableView

from pwchem.protocols import ProtGATK


class GATKViewer(ProtocolViewer):
    _label = 'GATK processing results'
    _targets = [ProtGATK]
    _environments = [DESKTOP_TKINTER]

    def _defineParams(self, form):
        form.addSection(label='GATK processing')
        form.addParam('summary', LabelParam, label='Show processing summary')
        if self.protocol.baseRecalibrator.get() and os.path.isfile(self.protocol._getRecalibrationTable()):
            form.addParam('table', LabelParam, label='Open recalibration table')

    def _getVisualizeDict(self):
        return {'summary': self._summary, 'table': self._table}

    def _summary(self, paramName=None):
        rows = [(line,) for line in self.protocol._summary()]
        TableView(headerList=['Processing'], dataList=rows, title='GATK processing',
                  height=min(20, max(3, len(rows))), width=1000)
        return []

    def _table(self, paramName=None):
        return [TextView(self.protocol._getRecalibrationTable())]
