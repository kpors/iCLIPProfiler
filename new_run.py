#!/usr/bin/env python3
"""Set up a run folder for iCLIPProfiler.

    python /path/to/iCLIPProfiler/new_run.py <run folder>

Creates <run folder>/ with
    config.yaml    copy of the pipeline's config.yaml, to edit. reference_dir points to the
                   shared <pipeline>/reference/ folder, so the genome is downloaded and the STAR
                   index built only once for all runs
    files/         put (or link) your raw FASTQ files here
    workflow.py    a 3-line stub that loads the pipeline with this folder's config.yaml

Then run every gwf command from inside the run folder. gwf keeps the state and logs
of this run in <run folder>/.gwf/, so several runs never get in each other's way.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

STUB = '''# iCLIPProfiler run folder (made by new_run.py). Run gwf commands from this folder.
import os
import runpy

os.environ['ICLIP_CONFIG'] = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'config.yaml')
gwf = runpy.run_path({pipeline!r})['gwf']
'''


def write_config(path):
    """Copy the pipeline's config.yaml, pointing reference_dir at the shared reference folder."""
    shared = os.path.join(HERE, 'reference')
    with open(os.path.join(HERE, 'config.yaml')) as fh:
        text = fh.read()
    line = 'reference_dir: reference\n'
    if line not in text:
        sys.exit('config.yaml has no "reference_dir: reference" line; set reference_dir by hand')
    note = '# Shared by all runs: downloaded and indexed once in the pipeline folder\n'
    text = text.replace(line, f'{note}reference_dir: {shared}\n')
    with open(path, 'w') as fh:
        fh.write(text)


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    run = os.path.abspath(sys.argv[1])
    os.makedirs(os.path.join(run, 'files'), exist_ok=True)
    for name, make in (('config.yaml', write_config),
                       ('workflow.py', lambda p: open(p, 'w').write(
                           STUB.format(pipeline=os.path.join(HERE, 'workflow.py'))))):
        path = os.path.join(run, name)
        if os.path.exists(path):
            print(f'kept existing {path}')
        else:
            make(path)
            print(f'created {path}')
    print(f'''
Next:
  1. put your sample sheet in {run}/ and your FASTQ files (or links) in {run}/files/
  2. edit {run}/config.yaml: account, sample_sheet
     reference files go (once) in {os.path.join(HERE, 'reference', 'downloads')}/
  3. cd {run}
     python {os.path.join(HERE, 'samplesheet.py')} <sample sheet> files
     gwf config set backend slurm
     gwf status''')


if __name__ == '__main__':
    main()
