"""Regressions for the December 2026 audit, including native pooling and restarts."""
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'bin'))
from metadata_io import read_metadata_table, read_trait_table
from make_metadata import guess_sample_id
from run_state import prepare


def command(args, **kwargs):
    return subprocess.run(list(map(str, args)), capture_output=True, text=True, timeout=30, **kwargs)


class MetadataTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)

    def test_hyphen_ids_survive_tsv_csv_and_header_order(self):
        for content in ('sample_id\ttrait\nS-001\t0\nS-002\t1\n',
                        '"trait","sample_id"\n"0","S-001"\n"1","S-002"\n',
                        'id;trait\nS-001;0\nS-002;1\n'):
            with self.subTest(content=content):
                file = self.work/'traits.txt'; file.write_text(content)
                self.assertEqual(read_trait_table(file), {'S-001':'0', 'S-002':'1'})

    def test_normalization_rejects_missing_third_or_conflicting_labels_without_rewriting(self):
        for invalid in ('NA', '', '2', 'case?', 'unknown'):
            with self.subTest(invalid=invalid):
                file = self.work/'metadata.tsv'
                content = f'path\tsample_id\ttrait\n/a\ta\t0\n/b\tb\t1\n/c\tc\t{invalid}\n'
                file.write_text(content)
                result = command([sys.executable, ROOT/'bin/normalize_metadata_1.py', '--in', file])
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(file.read_text(), content)
        file.write_text('path\tsample_id\ttrait\n/a\ta\t0\n/b\ta\t1\n')
        with self.assertRaisesRegex(ValueError, 'inconsistent'):
            read_metadata_table(file)

    def test_valid_aliases_are_explicit_and_input_is_preserved(self):
        file = self.work/'metadata.tsv'
        content = 'path\tsample_id\ttrait\n/a\ta\tM\n/b\tb\tfemale\n'
        file.write_text(content)
        output = self.work/'normalized.tsv'
        result = command([sys.executable, ROOT/'bin/normalize_metadata_1.py', '--in', file, '--output', output])
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(file.read_text(), content)
        self.assertEqual(read_metadata_table(output)[2], ['female','male'])

    def test_duplicate_ids_and_duplicate_read_paths_fail(self):
        file = self.work/'traits.tsv'
        file.write_text('sample_id\ttrait\na\t0\na\t1\n')
        with self.assertRaisesRegex(ValueError, 'Duplicate'):
            read_trait_table(file)
        file.write_text('path\tsample_id\ttrait\n/a\ta\t0\n/a\tb\t1\n')
        with self.assertRaisesRegex(ValueError, 'more than once'):
            read_metadata_table(file)

    def test_discovery_does_not_guess_ambiguous_or_partial_ids(self):
        self.assertEqual(guess_sample_id('S-001_R1.fastq.gz', ['S-001','S-002']), 'S-001')
        for name, ids in [('S-001_S-002_R1.fq',['S-001','S-002']), ('S100_R1.fq',['S1','S2'])]:
            with self.assertRaisesRegex(ValueError, 'expected one'):
                guess_sample_id(name, ids)

    def test_metadata_only_with_hyphen_ids(self):
        for sid in ('S-001','S-002'):
            (self.work/f'{sid}_R1.fq').write_text('@r\nACGT\n+\nIIII\n')
        traits = self.work/'traits.tsv'; traits.write_text('sample_id\ttrait\nS-001\t0\nS-002\t1\n')
        result = command(['bash', ROOT/'BiTUGA.sh', '--make-metadata-only', '--input-dir', self.work,
                          '--trait-info', traits, '--out-dir', self.work/'run'])
        self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
        _, samples, labels = read_metadata_table(self.work/'run/metadata.tsv')
        self.assertEqual(set(samples), {'S-001','S-002'})
        self.assertEqual(labels, ['0','1'])


@unittest.skipUnless((ROOT/'bin/kmc_tools').is_file(), 'Build KMC tools first')
class PoolCounterTests(unittest.TestCase):
    @staticmethod
    def database(path, count):
        # Valid one-k-mer KMC1 fixture, with the one-byte counters of sample KMC DBs.
        header = struct.pack('<IIIIIIQ',5,0,1,1,2,4294967295,1) + bytes(32)
        path.with_suffix('.kmc_pre').write_bytes(b'KMCP'+struct.pack('<QQQQ',0,1,1,1)+header+struct.pack('<I',64)+b'KMCP')
        path.with_suffix('.kmc_suf').write_bytes(b'KMCS'+bytes([0,count])+b'KMCS')

    def test_union_crosses_127_carriers_without_counter_saturation(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            sample = work/'sample'; self.database(sample, 2)
            pool = work/'results/pooled_kmc_files/pooled_A'
            pool.parent.mkdir(parents=True)
            self.database(pool, 254)
            for expected in (256,258,260):
                result = command([ROOT/'bin/update_pool_1.sh', '--sample-db', sample, '--trait','A',
                                  '--outdir',work/'results','--kmc-bin',ROOT/'bin','--threads','1'])
                self.assertEqual(result.returncode,0,result.stderr)
                dumped = work/'counts.txt'
                result = command([ROOT/'bin/kmc_tools','transform',pool,'dump',dumped])
                self.assertEqual(result.returncode,0,result.stderr)
                self.assertEqual(dumped.read_text().strip(),f'AAAAA\t{expected}')


class RunStateTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.meta = self.work/'metadata.tsv'
        for sid in ('a','b'):(self.work/f'{sid}.fq').write_text('@r\nACGT\n+\nIIII\n')
        self.meta.write_text('path\tsample_id\ttrait\n'+''.join(
            f'{self.work/s}.fq\t{s}\t{i}\n' for i,s in enumerate(('a','b'))))
        self.settings = [('5','fdr','bh')]
        prepare(self.work,self.meta,ROOT,self.settings,0)
        self.marker = self.work/'logging/.pass5.done'
        self.marker.touch()
        for file in ('statistics/unitig_association_stats.txt','statistics/unitig_association_details.tsv','significant_unitigs.fa'):
            path=self.work/'results'/file;path.parent.mkdir(parents=True,exist_ok=True);path.touch()

    def test_same_run_reuses_markers(self):
        prepare(self.work,self.meta,ROOT,self.settings,0)
        self.assertTrue(self.marker.exists())

    def test_changed_settings_require_early_enough_restart(self):
        before=(self.work/'logging/run_state.json').read_bytes()
        with self.assertRaisesRegex(ValueError,'--start-pass 5'):
            prepare(self.work,self.meta,ROOT,[('5','fdr','none')],0)
        self.assertEqual((self.work/'logging/run_state.json').read_bytes(),before)
        self.assertTrue(self.marker.exists())
        prepare(self.work,self.meta,ROOT,[('5','fdr','none')],5)
        self.assertFalse(self.marker.exists())

    def test_changed_reads_reject_late_restart(self):
        (self.work/'a.fq').write_text('@r\nTGCA\n+\nIIII\n')
        with self.assertRaisesRegex(ValueError,'--start-pass 1'):
            prepare(self.work,self.meta,ROOT,self.settings,5)
        self.assertTrue(self.marker.exists())

    def test_changed_metadata_rejects_late_restart(self):
        self.meta.write_text(self.meta.read_text().replace('\ta\t0','\ta\t1').replace('\tb\t1','\tb\t0'))
        with self.assertRaisesRegex(ValueError,'--start-pass 1'):
            prepare(self.work,self.meta,ROOT,self.settings,5)

    def test_legacy_marker_and_missing_artifact_are_not_trusted(self):
        (self.work/'results/significant_unitigs.fa').unlink()
        with self.assertRaisesRegex(ValueError,'missing output'):
            prepare(self.work,self.meta,ROOT,self.settings,0)
        (self.work/'logging/run_state.json').unlink()
        with self.assertRaisesRegex(ValueError,'legacy'):
            prepare(self.work,self.meta,ROOT,self.settings,0)


class EntrypointTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup)
        self.work=Path(tmp.name); self.repo=self.work/'repo'; self.repo.mkdir()
        shutil.copy2(ROOT/'BiTUGA.sh',self.repo/'BiTUGA.sh')
        (self.repo/'bin').mkdir()
        for file in (ROOT/'bin').iterdir():
            if file.suffix in ('.py','.sh'):shutil.copy2(file,self.repo/'bin'/file.name)
        # Passes I-IV are fixture outputs; this stub must never execute.
        binary=self.repo/'bin/merge2stats';binary.write_text('#!/bin/sh\nexit 99\n');binary.chmod(0o755)
        self.out=self.work/'run';self.out.mkdir()
        self.meta=self.work/'metadata.tsv'
        rows=['path\tsample_id\ttrait\n']
        for trait in ('0','1'):
            for i in range(5):
                sid=f'{trait}_{i}';file=self.work/f'{sid}.fq';file.write_text('@r\nACGT\n+\nIIII\n')
                rows.append(f'{file}\t{sid}\t{trait}\n')
        self.meta.write_text(''.join(rows))
        # Also exercises --metadata without --input-dir on macOS Bash 3.2.
        self.cmd=['bash',self.repo/'BiTUGA.sh','--metadata',self.meta,'--out-dir',self.out,'--skip-plots','--read-layout','single']
        initial=command(self.cmd+['--end-pass','0'])
        self.assertEqual(initial.returncode,0,initial.stdout+initial.stderr)
        results=self.out/'results';stats=results/'statistics';stats.mkdir(parents=True,exist_ok=True)
        pool=results/'pooled_kmc_files';pool.mkdir()
        for trait in ('0','1'):
            for ext in ('.kmc_pre','.kmc_suf'):(pool/f'pooled_{trait}{ext}').touch()
        (results/'candidate_kmers.fasta').write_text('>x\nACGT\n')
        (results/'unitigs.fa').write_text('>x\n'+'ACGT'*20+'\n')
        (stats/'unitig_statistics.txt').write_text('n_unitigs\t1\n')
        self.presence=results/'unitig_presence.tsv'
        self.presence.write_text('unitig\t0\t1\nx\t5\t0\n')
        for i in range(1,5):(self.out/f'logging/.pass{i}.done').touch()

    def test_failed_fisher_does_not_get_success_checkpoint_and_retry_runs(self):
        self.presence.write_text('unitig\t0\t1\nx\t99\t0\n')
        first=command(self.cmd+['--start-pass','5'])
        self.assertNotEqual(first.returncode,0)
        self.assertFalse((self.out/'logging/.pass5.done').exists())
        self.presence.write_text('unitig\t0\t1\nx\t5\t0\n')
        retry=command(self.cmd)
        self.assertEqual(retry.returncode,0,retry.stdout+retry.stderr)
        self.assertIn('Pass V start',retry.stdout)
        self.assertTrue((self.out/'logging/.pass5.done').exists())
        self.assertIn('>x',(self.out/'results/significant_unitigs.fa').read_text())

    def test_no_hits_after_rerun_clears_old_group_fastas(self):
        first=command(self.cmd+['--start-pass','5','--fisher-split-by-bias'])
        self.assertEqual(first.returncode,0,first.stdout+first.stderr)
        target=self.out/'results/significant_unitigs_0.fa'
        self.assertIn('>x',target.read_text())
        self.presence.write_text('unitig\t0\t1\nx\t2\t2\n')
        second=command(self.cmd+['--start-pass','5','--fisher-split-by-bias'])
        self.assertEqual(second.returncode,0,second.stdout+second.stderr)
        for suffix in ('','_0','_1'):
            self.assertEqual((self.out/f'results/significant_unitigs{suffix}.fa').read_text(),'')


@unittest.skipUnless(all((ROOT/'bin'/name).is_file() for name in
                        ('nt_mini_matcher.x','postprocess_minimatcher','merge_matches')),
                     'Build native matching tools first')
class SyntheticReadAssociationTests(unittest.TestCase):
    def test_known_signal_and_permuted_labels_through_matching_and_statistics(self):
        import random
        with tempfile.TemporaryDirectory() as directory:
            work=Path(directory); rng=random.Random(741)
            sequences=[''.join(rng.choices('ACGT',k=80)) for _ in range(2)]
            # BCALM uses numeric unitig IDs: 0 is the signal, 1 occurs twice in each group.
            read_paths=[]
            for i in range(10):
                path=work/f'S-{i:03}.fq';read_paths.append(path)
                seqs=([sequences[0]] if i<5 else []) + ([sequences[1]] if i in (0,1,5,6) else [])
                if not seqs:seqs=[''.join(rng.choices('ACGT',k=80))]
                path.write_text(''.join(f'@r{j}_{copy}\n{seq}\n+\n'+('I'*80)+'\n'
                                        for j,seq in enumerate(seqs) for copy in range(4)))
            for case,group_a,expected_hits in [('known',set(range(5)),{'0'}),
                                              ('permuted',{0,2,4,6,8},set())]:
                with self.subTest(case=case):
                    out=work/case;stats=out/'results/statistics';stats.mkdir(parents=True)
                    (out/'results/unitigs.fa').write_text(''.join(
                        f'>{name}\n{seq}\n' for name,seq in zip(('0','1'),sequences)))
                    (stats/'unitig_statistics.txt').write_text(
                        'k\t31\nn_unitigs\t2\nmedian_len\t80\nmax_len\t80\n# length_histogram\nlength\tcount\n80\t2\n')
                    metadata=out/'metadata.tsv'
                    metadata.write_text('path\tsample_id\ttrait\n'+''.join(
                        f'{path}\tS-{i:03}\t{"A" if i in group_a else "B"}\n'
                        for i,path in enumerate(read_paths)))
                    matched=command([sys.executable,ROOT/'bin/orchestrator_4.py','--outdir',out,
                                     '--metadata',metadata,'--threads','4','--sample-jobs','2','--query-split-size','4'])
                    self.assertEqual(matched.returncode,0,matched.stdout+matched.stderr)
                    tested=command([sys.executable,ROOT/'bin/orchestrator_5.py','--outdir',out,'--metadata',metadata])
                    self.assertEqual(tested.returncode,0,tested.stdout+tested.stderr)
                    ids={line[1:].split()[0] for line in (out/'results/significant_unitigs.fa').read_text().splitlines()
                         if line.startswith('>')}
                    self.assertEqual(ids,expected_hits, (out/"results/unitig_presence.tsv").read_text()+matched.stdout+(stats/"unitig_association_details.tsv").read_text())
