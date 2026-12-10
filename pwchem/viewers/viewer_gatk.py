# **************************************************************************
# *
# * Authors:     Laura Pérez Liens (laura.perez@cnb.csic.es)
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 3 of the License, or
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

import math
import os

from pyworkflow.protocol.params import LabelParam
from pyworkflow.viewer import DESKTOP_TKINTER, ProtocolViewer
from pwem.viewers import EmPlotter

from pwchem.protocols import ProtGATK
from .viewer_alignment import AlignmentViewer


BQSR_TITLE = 'Base quality recalibration'
MISMATCH = 'M'


def readGATKReport(path):
    """Parse a GATK report (e.g. a BaseRecalibrator table) into
    {tableName: [ {column: value} ]}. Values are kept as strings."""
    tables, name, columns = {}, None, None
    with open(path) as handle:
        for line in handle:
            line = line.rstrip('\n')
            if line.startswith('#:GATKTable:'):
                field = line.split(':')[2]
                if not field.isdigit():
                    name, columns = field, None
                    tables[name] = []
            elif not line.strip():
                name, columns = None, None
            elif name is not None and columns is None:
                columns = line.split()
            elif name is not None:
                tables[name].append(dict(zip(columns, line.split())))
    return tables


def phredFromErrors(errors, observations):
    """Empirical Phred quality with the same +1/+2 smoothing GATK uses."""
    return -10 * math.log10((errors + 1) / (observations + 2))


def aggregateCovariate(rows, covariate):
    """Aggregate RecalTable2 mismatch rows of one covariate over read groups
    and reported qualities. Returns {value: (reportedQ, empiricalQ, observations)},
    where reportedQ is the quality implied by the expected number of errors."""
    sums = {}
    for row in rows:
        if row['CovariateName'] != covariate or row['EventType'] != MISMATCH:
            continue
        observations = int(row['Observations'])
        expected = observations * 10 ** (-int(row['QualityScore']) / 10)
        acc = sums.setdefault(row['CovariateValue'], [0, 0.0, 0.0])
        acc[0] += observations
        acc[1] += float(row['Errors'])
        acc[2] += expected
    return {value: (-10 * math.log10(expected / obs) if expected else None,
                    phredFromErrors(errors, obs), obs)
            for value, (obs, errors, expected) in sums.items() if obs}


class GATKViewer(ProtocolViewer):
    """Final alignment in IGV and the BaseRecalibrator model: how far the
    sequencer-reported base qualities are from the observed mismatch rate."""

    _label = 'GATK results viewer'
    _targets = [ProtGATK]
    _environments = [DESKTOP_TKINTER]

    def _defineParams(self, form):
        form.addSection(label='GATK results')
        available = self._availableActions()
        if 'showAlignment' in available:
            group = form.addGroup('Alignment')
            group.addParam('showAlignment', LabelParam, label='Open final BAM in IGV',
                           help='With SplitNCigarReads, spliced reads appear as separate '
                                'supplementary records, one per exon segment.')
        if 'showRecalibration' in available:
            group = form.addGroup(BQSR_TITLE)
            group.addParam('showRecalibration', LabelParam, label='Show recalibration report',
                           help='Reported versus empirical base quality, and the quality error '
                                'by machine cycle and by sequence context (mismatches, at known '
                                'variant sites excluded). Points far from the diagonal or from '
                                'zero are the biases that ApplyBQSR corrects.')

    def _getVisualizeDict(self):
        return {'showAlignment': self._showAlignment, 'showRecalibration': self._showRecalibration}

    def _availableActions(self):
        actions = set()
        output = getattr(self.protocol, 'outputAlignment', None)
        if output is not None and output.getFileName() and os.path.isfile(output.getFileName()):
            actions.add('showAlignment')
        if self.protocol.baseRecalibrator.get() and os.path.isfile(self.protocol._getRecalibrationTable()):
            actions.add('showRecalibration')
        return actions

    def _showAlignment(self, paramName=None):
        try:
            viewer = AlignmentViewer(project=self.getProject(), parent=self.formWindow)
            return viewer._visualize(self.protocol.outputAlignment)
        except (OSError, RuntimeError, AttributeError) as error:
            return [self.errorMessage(str(error), 'GATK alignment')]

    def _showRecalibration(self, paramName=None):
        try:
            tables = readGATKReport(self.protocol._getRecalibrationTable())
            overall = [row for row in tables['RecalTable0'] if row['EventType'] == MISMATCH]
            byQuality = [row for row in tables['RecalTable1'] if row['EventType'] == MISMATCH]
            covariates = tables['RecalTable2']
        except (OSError, KeyError, ValueError) as error:
            return [self.errorMessage('Could not read the recalibration table: {}'.format(error),
                                      BQSR_TITLE)]
        if not byQuality:
            return [self.infoMessage('The recalibration table has no mismatch data.', BQSR_TITLE)]

        summary = '; '.join('{}: reported Q{:.1f}, empirical Q{:.1f}, {:,} bases'.format(
            row['ReadGroup'], float(row['EstimatedQReported']), float(row['EmpiricalQuality']),
            int(row['Observations'])) for row in overall)
        plot = EmPlotter(x=1, y=3, windowTitle=BQSR_TITLE, figsize=(18, 5.5))
        plot.figure.suptitle(summary, fontsize=9)
        self._plotQuality(plot, byQuality)
        self._plotCovariate(plot, covariates, 'Cycle', 'Machine cycle (negative: second read of pair)',
                            key=int, style='line')
        self._plotCovariate(plot, covariates, 'Context', 'Sequence context (preceding base + base)',
                            key=str, style='bar')
        plot.tightLayout()
        plot.figure.subplots_adjust(top=0.85)
        return [plot]

    @staticmethod
    def _plotQuality(plot, rows):
        ax = plot.createSubPlot('Reported vs empirical quality', 'Reported quality (Phred)',
                                'Empirical quality (Phred)')
        readGroups = {}
        for row in rows:
            readGroups.setdefault(row['ReadGroup'], []).append(
                (int(row['QualityScore']), float(row['EmpiricalQuality']), int(row['Observations'])))
        top = 0
        for readGroup, points in readGroups.items():
            points.sort()
            reported, empirical, observations = zip(*points)
            biggest = max(observations)
            sizes = [20 + 180 * math.sqrt(obs / biggest) for obs in observations]
            ax.plot(reported, empirical, alpha=0.4)
            ax.scatter(reported, empirical, s=sizes, alpha=0.7, label=readGroup)
            top = max(top, max(reported), max(empirical))
        ax.plot([0, top + 2], [0, top + 2], 'k--', linewidth=0.8, label='Perfect calibration')
        ax.set_xlim(0, top + 2)
        ax.set_ylim(0, top + 2)
        ax.legend(fontsize=8)

    @staticmethod
    def _plotCovariate(plot, rows, covariate, xlabel, key, style):
        ax = plot.createSubPlot('Quality error by {}'.format(covariate.lower()), xlabel,
                                'Empirical - reported quality')
        values = aggregateCovariate(rows, covariate)
        points = sorted(((key(value), empirical - reported) for value, (reported, empirical, _)
                         in values.items() if reported is not None), key=lambda point: point[0])
        ax.axhline(0, color='k', linestyle='--', linewidth=0.8)
        if not points:
            ax.text(0.5, 0.5, 'No data', ha='center', va='center', transform=ax.transAxes)
            return
        labels, deltas = zip(*points)
        if style == 'bar':
            ax.bar(range(len(labels)), deltas, color=['#c0504d' if d < 0 else '#4c9a6a' for d in deltas])
            ax.set_xticks(range(len(labels)))
            ax.set_xticklabels(labels, rotation=90, fontsize=7)
        else:
            ax.plot(labels, deltas, '.', markersize=3)
