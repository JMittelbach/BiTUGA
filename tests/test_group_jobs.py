import json
import os
from pathlib import Path
import signal
import shutil
import subprocess
import sys
import tempfile
import time
import unittest

ROOT = Path(__file__).resolve().parents[1]

# Lightweight KMC stand-in emits a valid database; unions use the real kmc_tools.
FAKE_KMC = r'''#!/usr/bin/env python3
import json, os, struct, sys, time
from pathlib import Path
args = sys.argv[1:]
base = Path(args[-2]); sid = base.name.removesuffix('_raw')
events = Path(os.environ['GROUP_EVENTS'])
def event(kind):
    with events.open('a') as handle:
        handle.write(json.dumps({'sid':sid,'kind':kind,'time':time.monotonic(),
                                'pid':os.getpid(),'args':args})+'\n')
event('start')
if os.environ.get('GROUP_HOLD'):
    time.sleep(30)
if os.environ.get('GROUP_FAIL'):
    if sid == 'A1':
        deadline = time.monotonic()+10
        while time.monotonic()<deadline:
            if any(json.loads(line)['sid']=='B1' for line in events.read_text().splitlines()):
                sys.exit(7)
            time.sleep(.02)
        sys.exit(8)
    time.sleep(30)
else:
    time.sleep(.2)
header = struct.pack('<IIIIIIQ',5,0,1,1,2,4294967295,1)+bytes(32)
base.with_suffix('.kmc_pre').write_bytes(b'KMCP'+struct.pack('<QQQQ',0,1,1,1)+header+struct.pack('<I',64)+b'KMCP')
base.with_suffix('.kmc_suf').write_bytes(b'KMCS'+bytes([0,2])+b'KMCS')
print('Stats:\nNo. of unique counted k-mers: 1\nTotal no. of reads: '+str(int(sid[1:])))
event('end')
'''


@unittest.skipUnless((ROOT/'bin/kmc_tools').is_file(), 'Build KMC tools first')
class GroupPoolTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.work = Path(self.tmp.name)
        self.bindir = self.work/'bin'; self.bindir.mkdir()
        (self.bindir/'kmc').write_text(FAKE_KMC); (self.bindir/'kmc').chmod(0o755)
        (self.bindir/'kmc_tools').symlink_to(ROOT/'bin/kmc_tools')
        self.meta = self.work/'metadata.tsv'
        rows = ['path\tsample_id\ttrait\n']
        for sid in ('A1','B1','A2','B2'):
            path = self.work/f'{sid}.fq'; path.write_text('@r\nAAAAA\n+\nIIIII\n')
            rows.append(f'{path}\t{sid}\t{sid[0]}\n')
        self.meta.write_text(''.join(rows))

    def run_groups(self, jobs, fail=False, threads='5', memory='5'):
        out = self.work/f'jobs{jobs}'
        events = self.work/f'events{jobs}.jsonl'
        env = os.environ.copy(); env['GROUP_EVENTS'] = str(events)
        if fail:
            env['GROUP_FAIL'] = '1'
        result = subprocess.run(['bash',str(ROOT/'bin/build_groups_1.sh'),
            '--metadata',str(self.meta),'--outdir',str(out),'--kmc-bin',str(self.bindir),
            '--group-jobs',str(jobs),'--threads',threads,'--mem-gb',memory,'--k','5'],
            capture_output=True,text=True,env=env,timeout=20)
        return result,out,[json.loads(line) for line in events.read_text().splitlines()] if events.exists() else []

    def test_serial_and_parallel_pools_stats_and_resource_budgets(self):
        outputs=[]
        for jobs in (1,2):
            result,out,events=self.run_groups(jobs)
            self.assertEqual(result.returncode,0,result.stdout+result.stderr)
            self.assertEqual(len(events),8)
            active=set(); peak=0
            for event in events:
                sid=event['sid']
                if event['kind']=='start':
                    self.assertFalse(any(other[0]==sid[0] for other in active))
                    active.add(sid);peak=max(peak,len(active))
                    self.assertIn(f'-t{5//jobs}',event['args'])
                    self.assertIn(f'-m{5//jobs}',event['args'])
                else:
                    active.remove(sid)
            self.assertEqual(peak,jobs)
            self.assertFalse(active)
            self.assertFalse((out/'tmp').exists())
            for trait in ('A','B'):
                dump=out/f'{trait}.txt'
                result=subprocess.run([str(ROOT/'bin/kmc_tools'),'transform',
                    str(out/f'results/pooled_kmc_files/pooled_{trait}'),'dump',str(dump)],
                    capture_output=True,text=True)
                self.assertEqual(result.returncode,0,result.stderr)
                self.assertEqual(dump.read_text().strip(),'AAAAA\t4')
                self.assertTrue((out/f'logging/build_pooled_kmc_files.{trait}.log').is_file())
            outputs.append((out/'results/statistics/kmer_stats_per_sample.tsv').read_text())
        self.assertEqual(outputs[0],outputs[1])
        self.assertIn('A1\tA\t0\t0\t0\t1\t0\t1\t0',outputs[0])
        self.assertIn('B2\tB\t0\t0\t0\t1\t0\t2\t0',outputs[0])

    def test_failure_cancels_other_group_and_does_not_publish_statistics(self):
        started=time.monotonic()
        result,out,events=self.run_groups(2,fail=True)
        self.assertNotEqual(result.returncode,0)
        self.assertLess(time.monotonic()-started,15)
        self.assertEqual({e['sid'] for e in events},{'A1','B1'})
        self.assertTrue(all(e['kind']=='start' for e in events))
        self.assertFalse((out/'results/statistics/kmer_totals.tsv').exists())
        self.assertIn('Group processing failed',result.stderr)
        # The slow KMC descendant must be gone when the shell returns.
        pid=next(e['pid'] for e in events if e['sid']=='B1')
        deadline=time.monotonic()+3
        while time.monotonic()<deadline:
            try:
                os.kill(pid,0)
            except ProcessLookupError:
                break
            time.sleep(.05)
        else:
            self.fail(f'Cancelled KMC process {pid} is still alive')

    def test_rejects_insufficient_resources_and_invalid_concurrency(self):
        for jobs,threads,memory in ((2,'1','5'),(2,'5','1'),(3,'5','5')):
            result,out,events=self.run_groups(jobs,threads=threads,memory=memory)
            self.assertNotEqual(result.returncode,0)
            self.assertIn('--group-jobs',result.stderr)
            self.assertFalse(events)

    def test_entrypoint_forwards_budgets_and_only_checkpoints_success(self):
        repo=self.work/'repo';(repo/'bin').mkdir(parents=True)
        shutil.copy2(ROOT/'BiTUGA.sh',repo/'BiTUGA.sh')
        for file in (ROOT/'bin').iterdir():
            if file.suffix in ('.py','.sh'):
                shutil.copy2(file,repo/'bin'/file.name)
        unused=repo/'bin/merge2stats';unused.write_text('#!/bin/sh\nexit 99\n');unused.chmod(0o755)
        for fail in (False,True):
            out=self.work/('failure' if fail else 'success')
            events=self.work/('entry-fail.jsonl' if fail else 'entry-ok.jsonl')
            env=os.environ.copy();env['GROUP_EVENTS']=str(events)
            if fail:env['GROUP_FAIL']='1'
            result=subprocess.run(['bash',str(repo/'BiTUGA.sh'),'--metadata',str(self.meta),
                '--out-dir',str(out),'--kmc-bin',str(self.bindir),'--group-jobs','2',
                '--threads','6','--mem-gb','4','--k','5','--end-pass','1','--skip-plots'],
                capture_output=True,text=True,env=env,timeout=30)
            self.assertEqual(result.returncode == 0,not fail,result.stdout+result.stderr)
            self.assertEqual((out/'logging/.pass1.done').exists(),not fail)
            for event in map(json.loads,events.read_text().splitlines()):
                self.assertIn('-t3',event['args'])
                self.assertIn('-m2',event['args'])

    def test_termination_reaps_group_descendants_before_returning(self):
        events=self.work/'cancel.jsonl';out=self.work/'cancel'
        env=os.environ.copy();env['GROUP_EVENTS']=str(events);env['GROUP_HOLD']='1'
        process=subprocess.Popen(['bash',str(ROOT/'bin/build_groups_1.sh'),
            '--metadata',str(self.meta),'--outdir',str(out),'--kmc-bin',str(self.bindir),
            '--group-jobs','2','--threads','4','--mem-gb','4'],
            stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,env=env)
        try:
            deadline=time.monotonic()+10
            starts=[]
            while time.monotonic()<deadline:
                starts=[json.loads(line) for line in events.read_text().splitlines()] if events.exists() else []
                if len(starts)==2:break
                time.sleep(.05)
            self.assertEqual(len(starts),2)
            process.send_signal(signal.SIGTERM)
            self.assertNotEqual(process.wait(timeout=10),0)
            for event in starts:
                deadline=time.monotonic()+3
                while time.monotonic()<deadline:
                    try:os.kill(event['pid'],0)
                    except ProcessLookupError:break
                    time.sleep(.05)
                else:self.fail(f"KMC descendant {event['pid']} survived cancellation")
            self.assertFalse((out/'results/statistics/kmer_totals.tsv').exists())
        finally:
            if process.poll() is None:
                process.terminate();process.wait(timeout=10)
