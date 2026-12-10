# ***************************************************************************
# *
# * Authors:     Laura Pérez Liens (laura.perez@cnb.csic.es)
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307 USA
# *
# * All comments concerning this program package may be sent to the
# * e-mail address 'scipion@cnb.csic.es'
# ***************************************************************************

import csv
import os
import tempfile
import unittest

from pwchem.objects import VCFFile
from pwchem.protocols import ProtArriba, ProtPVACSeq

CSQ = ('##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. '
       'Format: Allele|Consequence|SYMBOL|Feature|Protein_position|Amino_acids|FrameshiftSequence|'
       'WildtypeProtein">\n')
VCF = ('##fileformat=VCFv4.2\n' + CSQ +
       '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tnormalS\ttumorS\n'
       '1\t100\t.\tC\tG\t.\tPASS\tCSQ=G|missense_variant|CROCC|ENST01.10|1395|R/G||\tGT\t0/0\t0/1\n'
       '1\t200\t.\tAC\tA\t.\tPASS\tCSQ=-|frameshift_variant|ARH|ENST02.8|1153|H/X||,'
       '-|frameshift_variant|ARH|ENST03.1|926|H/X||\tGT\t0/0\t0/1\n'
       '1\t300\t.\tGTGA\tG\t.\tPASS\tCSQ=-|inframe_deletion|ACTL8|ENST04.2|51-52|VS/G||\tGT\t0/0\t0/1\n')
FASTA = ('>WT.1.CROCC.ENST01.10.missense.1395R/G\nHARGLELKLEAARAEAAELGLRLSA\n'
         '>WT.2.ARH.ENST02.8.FS.1153AC/A\nPRAEEDKPDGQAHEPMPDSHVGRE\n'
         '>WT.3.ARH.ENST03.1.FS.926AC/A\nPRAEEDKPDGQAHEPMPDSHVGRE\n'
         '>WT.4.ACTL8.ENST04.2.inframe_del.51-52VS/G\nKENPGPSYARRRVSLGIDICHPDTFS\n'
         '>MT.1.CROCC.ENST01.10.missense.1395R/G\nHARGLELKLEAAGAEAAELGLRLSA\n'
         '>MT.2.ARH.ENST02.8.FS.1153AC/A\nPRAEEDKPDGQAQSPCPIATWAES\n'
         '>MT.3.ARH.ENST03.1.FS.926AC/A\nPRAEEDKPDGQAQSPCPIATWAES\n'
         '>MT.4.ACTL8.ENST04.2.inframe_del.51-52VS/G\nKENPGPSYARRRGLGIDICHPDTFS\n')


class TestPVACSeqHelpers(unittest.TestCase):
    """Parsing of VEP/pVACseq outputs and the merged candidate report."""

    def setUp(self):
        self.work = tempfile.TemporaryDirectory()
        self.addCleanup(self.work.cleanup)
        self.vcf = self.write('annotated.vcf', VCF)
        self.fasta = self.write('peptides.fasta', FASTA)

    def write(self, name, text):
        path = os.path.join(self.work.name, name)
        with open(path, 'w') as handle:
            handle.write(text)
        return path

    def readCsv(self, path, delimiter=','):
        with open(path, newline='') as handle:
            return list(csv.DictReader(handle, delimiter=delimiter))

    def testFlank(self):
        self.assertEqual(ProtPVACSeq.getFlank(25), 12)
        self.assertEqual(ProtPVACSeq.getFlank(9), 4)

    def testSampleResolution(self):
        vcf = VCFFile(filename=self.vcf)
        with self.assertRaisesRegex(RuntimeError, 'several samples'):
            ProtPVACSeq.resolveSample(vcf)
        vcf.setTumorSample('tumorS')
        self.assertEqual(ProtPVACSeq.resolveSample(vcf), 'tumorS')
        self.assertEqual(ProtPVACSeq.resolveSample(vcf, 'normalS'), 'normalS')
        with self.assertRaisesRegex(RuntimeError, 'not in the VCF'):
            ProtPVACSeq.resolveSample(vcf, 'other')

    def testCsqRequiresPlugins(self):
        self.assertIn('FrameshiftSequence', ProtPVACSeq.readCsqFormat(self.vcf))
        path = self.write('plain.vcf', VCF.replace('|FrameshiftSequence|WildtypeProtein', ''))
        with self.assertRaisesRegex(RuntimeError, 'FrameshiftSequence'):
            ProtPVACSeq.readCsqFormat(path)

    def testPeptidesAreLinkedToVariants(self):
        rows = ProtPVACSeq.readPvacseqPeptides(self.fasta, ProtPVACSeq.readVariantIndex(self.vcf))
        self.assertEqual(len(rows), 4)
        byType = {row['variant_type']: row for row in rows}
        self.assertEqual(byType['missense']['variant'], '1:100:C>G')
        self.assertEqual(byType['missense']['wt_seq'], 'HARGLELKLEAARAEAAELGLRLSA')
        self.assertEqual(byType['FS']['variant'], '1:200:AC>A')
        self.assertEqual(byType['inframe_del']['variant'], '1:300:GTGA>G')
        self.assertEqual(byType['inframe_del']['transcript'], 'ENST04.2')
        self.assertEqual(byType['missense']['symbol'], 'CROCC')

    def testUnexpectedHeader(self):
        path = self.write('bad.fasta', '>peptide_1\nAAAA\n')
        with self.assertRaisesRegex(RuntimeError, 'Unexpected pVACseq FASTA header'):
            ProtPVACSeq.readPvacseqPeptides(path)

    def testReportWithFusionsAndExpression(self):
        rows = ProtPVACSeq.readPvacseqPeptides(self.fasta, ProtPVACSeq.readVariantIndex(self.vcf))
        fusion = dict.fromkeys(ProtArriba.PEPTIDE_COLUMNS, '')
        fusion.update({'seq': 'SATGFKQSSKALQRPVASDFEPQGL', 'symbol': 'BCR--ABL1', 'fusion_id': 'fusion_1',
                       'reading_frame': 'in-frame', 'breakpoint1': '22:1', 'breakpoint2': '9:2',
                       'window': 'SATGFKQSSKAL|QRPVASDFEPQGL'})
        peptides = os.path.join(self.work.name, 'fusion_peptides.csv')
        with open(peptides, 'w', newline='') as handle:
            writer = csv.DictWriter(handle, ProtArriba.PEPTIDE_COLUMNS)
            writer.writeheader()
            writer.writerow(fusion)
        rows.extend(ProtPVACSeq.readFusionPeptides(peptides))
        rows.append(dict(rows[0], seq='HARGXLK'))
        expression = {'CROCC': 5.0, 'ARH': 0.5, 'BCR--ABL1': 2.0}
        out = os.path.join(self.work.name, 'out')
        counts = ProtPVACSeq.writeReport(rows, out, expression)
        self.assertEqual(counts, {'effects': 5, 'peptides': 4, 'belowFPKM': 0, 'invalid': 1})
        candidates = self.readCsv(os.path.join(out, 'candidates.csv'))
        self.assertEqual(list(candidates[0])[:3], ['seq', 'symbol', 'FPKM'])
        self.assertEqual([row['symbol'] for row in candidates], ['CROCC', 'ARH', 'ACTL8', 'BCR--ABL1'])
        self.assertEqual(candidates[2]['FPKM'], '0.0')
        self.assertEqual(candidates[3]['source'], 'Arriba')
        self.assertEqual(candidates[3]['variant_type'], 'fusion_in-frame')
        # Unexpressed symbols count as 0 and are removed by a minimum FPKM.
        counts = ProtPVACSeq.writeReport(rows, out, expression, minimumFPKM=1)
        self.assertEqual(counts, {'effects': 2, 'peptides': 2, 'belowFPKM': 3, 'invalid': 1})
        self.assertEqual([row['symbol'] for row in self.readCsv(os.path.join(out, 'candidates.csv'))],
                         ['CROCC', 'BCR--ABL1'])

    def testReportWithoutExpressionDeduplicates(self):
        rows = ProtPVACSeq.readPvacseqPeptides(self.fasta, ProtPVACSeq.readVariantIndex(self.vcf))
        out = os.path.join(self.work.name, 'out')
        counts = ProtPVACSeq.writeReport(rows, out)
        self.assertEqual((counts['effects'], counts['peptides']), (4, 3))
        self.assertEqual(len(self.readCsv(os.path.join(out, 'mutations.tsv'), '\t')), 4)
        self.assertTrue(all(row['FPKM'] == '' for row in self.readCsv(os.path.join(out, 'candidates.csv'))))
        with open(os.path.join(out, 'peptides.fasta')) as handle:
            self.assertEqual(sum(1 for line in handle if line.startswith('>')), 3)


if __name__ == '__main__':
    unittest.main()
