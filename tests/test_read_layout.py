from pathlib import Path
import gzip
import random
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'bin'))
from read_layout import resolve_layout


class ReadLayoutTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.work = Path(self.tmp.name)

    def fastq(self, name, mate=None, read_id='read', n=4):
        path = self.work / name
        opener = gzip.open if name.endswith('.gz') else open
        with opener(path, 'wt') as handle:
            for i in range(n):
                suffix = f'/{mate}' if mate else ''
                handle.write(f'@{read_id}{i}{suffix}\nACGT\n+\nIIII\n')
        return str(path.resolve())

    def test_single_lanes_are_explicit_and_never_guessed_from_count(self):
        paths = [self.fastq('laneA.fq'), self.fastq('laneB.fq')]
        with self.assertRaisesRegex(ValueError, 'Ambiguous'):
            resolve_layout(paths)
        self.assertEqual(resolve_layout(paths, 'single'), (False, paths))
        self.assertEqual(resolve_layout(paths[:1]), (False, paths[:1]))

    def test_named_lanes_are_reordered_into_mate_pairs(self):
        paths = [self.fastq(f'S_L{lane}_R{mate}_001.fq.gz', mate) for mate in (2,1) for lane in (2,1)]
        paired, ordered = resolve_layout(paths)
        self.assertTrue(paired)
        self.assertEqual([Path(p).name for p in ordered],
                         [f'S_L{lane}_R{mate}_001.fq.gz' for lane in (1,2) for mate in (1,2)])

    def test_numeric_suffixes_and_explicit_nonstandard_pairs(self):
        for names in [('S_1.fq', 'S_2.fq'), ('forward.fq', 'reverse.fq')]:
            paths = [self.fastq(name, mate) for mate, name in enumerate(names, 1)]
            self.assertTrue(resolve_layout(paths, 'paired')[0])

    def test_missing_mixed_or_duplicate_mates_fail(self):
        r1 = self.fastq('S_R1.fq', 1)
        r2 = self.fastq('S_R2.fq', 2)
        lane = self.fastq('independent.fq')
        for paths in ([r1], [r1, lane], [r1, r1, r2]):
            with self.subTest(paths=paths), self.assertRaises(ValueError):
                resolve_layout(paths)
        self.assertFalse(resolve_layout([r1], 'single')[0])

    def test_wrong_mate_ids_orientation_and_short_lengths_fail(self):
        r1 = self.fastq('S_R1.fq', 1)
        for kwargs in ({'mate': 2, 'read_id': 'other'}, {'mate': 1}, {'mate': 2, 'n': 3}):
            r2 = self.fastq('S_R2.fq', **kwargs)
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                resolve_layout([r1, r2])
        with self.assertRaises(ValueError):
            resolve_layout([self.fastq('forward.fq', 1)], 'paired')

    def test_cli_rejects_bad_layout_before_starting_pipeline(self):
        result = subprocess.run(['bash', str(ROOT/'BiTUGA.sh'), '--read-layout', 'bogus'],
                                capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('--read-layout', result.stderr)


@unittest.skipUnless(all((ROOT/'bin'/name).is_file() for name in
                        ('nt_mini_matcher.x', 'postprocess_minimatcher', 'merge_matches')),
                     'Build native tools first')
class NativeReadLayoutTests(unittest.TestCase):
    def test_split_single_end_lanes_preserve_presence_and_auto_rejects_ambiguity(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            rng = random.Random(741)
            seq, other = [''.join(rng.choices('ACGT', k=80)) for _ in range(2)]
            for filename, sequence, n, start in [('A_all.fq',seq,4,0), ('A_laneA.fq',seq,2,0),
                                                ('A_laneB.fq',seq,2,2), ('B.fq',other,4,0)]:
                (work/filename).write_text(''.join(f'@r{i}\n{sequence}\n+\n'+('I'*80)+'\n'
                                                   for i in range(start, start+n)))
            outputs = []
            for case, files, mode in [('combined',['A_all.fq'],'auto'),
                                      ('split',['A_laneA.fq','A_laneB.fq'],'single'),
                                      ('split_serial',['A_laneA.fq','A_laneB.fq'],'single'),
                                      ('split_unsplit',['A_laneA.fq','A_laneB.fq'],'single'),
                                      ('ambiguous',['A_laneA.fq','A_laneB.fq'],'auto')]:
                out = work/case; stats = out/'results/statistics'; stats.mkdir(parents=True)
                (out/'results/unitigs.fa').write_text(f'>0\n{seq}\n')
                (stats/'unitig_statistics.txt').write_text(
                    'k\t31\nn_unitigs\t1\nmedian_len\t80\nmax_len\t80\n# length_histogram\nlength\tcount\n80\t1\n')
                meta=out/'metadata.tsv'; meta.write_text('path\tsample_id\ttrait\n'+
                    ''.join(f'{work/f}\tA\t0\n' for f in files)+f'{work}/B.fq\tB\t1\n')
                result = subprocess.run([sys.executable,'-B',str(ROOT/'bin/orchestrator_4.py'),
                    '--outdir',str(out),'--metadata',str(meta),'--threads',
                    '2' if case == 'split_serial' else '4','--sample-jobs','2',
                    '--query-split-size','0' if case == 'split_unsplit' else '4','--read-layout',mode], capture_output=True,text=True,timeout=60)
                if case == 'ambiguous':
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn('Ambiguous read layout', result.stderr)
                    self.assertFalse((out/'results/unitig_presence.tsv').exists())
                else:
                    self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
                    outputs.append((out/'results/unitig_presence.tsv').read_text())
            self.assertTrue(all(output == outputs[0] for output in outputs), outputs)
            self.assertIn('0\t1\t0', outputs[0])
