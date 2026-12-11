"""Run independent pool builders with bounded concurrency and process-tree cleanup."""
import argparse
import os
import signal
import subprocess
import time


def run_groups(commands, jobs):
    pending = iter(commands)
    active = []
    try:
        exhausted = False
        while active or not exhausted:
            # Detect failure before starting replacements.
            statuses = [(process, process.poll()) for process in active]
            for process, status in statuses:
                if status is not None and status != 0:
                    raise RuntimeError(f'Group worker failed with exit code {status}')
            active = [process for process, status in statuses if status is None]
            while not exhausted and len(active) < jobs:
                command = next(pending, None)
                if command is None:
                    exhausted = True
                    break
                active.append(subprocess.Popen(command, start_new_session=True))
            if active:
                time.sleep(0.05)
    finally:
        # Shell workers have KMC children: terminate their entire process groups.
        for process in active:
            try:
                os.killpg(process.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
        deadline = time.monotonic() + 5
        for process in active:
            try:
                process.wait(timeout=max(0, deadline-time.monotonic()))
            except subprocess.TimeoutExpired:
                pass
        for process in active:
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            process.wait()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, choices=(1, 2), required=True)
    parser.add_argument('--trait', action='append', required=True)
    parser.add_argument('command', nargs=argparse.REMAINDER)
    args = parser.parse_args()
    command = args.command[1:] if args.command[:1] == ['--'] else args.command
    if not command:
        parser.error('Missing worker command')
    def interrupted(signum, frame):
        raise SystemExit(128+signum)
    signal.signal(signal.SIGTERM, interrupted)
    try:
        run_groups([command + ['--worker-trait', trait] for trait in args.trait], args.jobs)
    except (RuntimeError, OSError) as exc:
        parser.exit(1, f'[group-jobs] {exc}\n')


if __name__ == '__main__':
    main()
