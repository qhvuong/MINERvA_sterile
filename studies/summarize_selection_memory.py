#!/usr/bin/env python3
"""Summarize per-job peak RSS from worker logs referenced by runningNotes.

Standard library only. Reads notes/logs and writes reports to --output-dir.
No selection changes, Git operations, job submissions or removals.
"""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import re
import shlex
import statistics


def note_directories(text):
    directories = set()
    expected = defaultdict(set)
    for token in re.findall(r'/(?:pnfs|exp|tmp)/[^\s\x1b\"\'<>]+', text):
        token = token.rstrip('),;]')
        path = Path(token)
        if path.name.endswith('_logs'):
            directories.add(str(path))
    for line in text.splitlines():
        if 'jobsub_submit' not in line:
            continue
        try:
            tokens = shlex.split(line[line.index('jobsub_submit'):])
            n = int(tokens[tokens.index('-N')+1])
        except (ValueError, IndexError):
            continue
        for i in range(len(tokens)-2):
            if tokens[i:i+2] == ['-d','LOGS']:
                directory = str(Path(tokens[i+2]))
                directories.add(directory)
                expected[directory].add(n)
    # Duplicate printed commands are counted once, not as additional jobs.
    return sorted(directories), expected


def read_job(item):
    sample, note, path = item
    row = dict(sample=sample, note=note, log=str(path), playlist='unknown', mode='unknown',
               peak_rss_kib=None, peak_rss_mib=None, peak_rss_gib=None,
               exit_status=None, selection_complete=False, status='unreadable',
               memory_records=0, issue='')
    try:
        text = path.read_text(errors='replace')
    except OSError as e:
        row['issue'] = str(e)
        return row
    match = re.search(r'-((?:me|le)[^-\s]+)-(mc|data)-', path.name, re.I)
    if match:
        row['playlist'], row['mode'] = match.group(1), match.group(2).lower()
    elif re.search(r'--mc[-_]only|[\"\']mc_only[\"\']\s*:\s*True',text):
        row['mode'] = 'mc'
    elif re.search(r'--data[-_]only|[\"\']data_only[\"\']\s*:\s*True',text):
        row['mode'] = 'data'
    peaks = [int(n) for n in re.findall(r'Maximum resident set size\s*\(kbytes\)\s*:\s*(\d+)',text)]
    exits = [int(n) for n in re.findall(r'Exit status\s*:\s*(-?\d+)',text)]
    row['memory_records'] = len(peaks)
    if peaks:
        peak = max(peaks)
        row.update(peak_rss_kib=peak, peak_rss_mib=peak/1024., peak_rss_gib=peak/1048576.)
    row['exit_status'] = exits[-1] if exits else None
    row['selection_complete'] = bool(re.search(r'selection is done for\s+',text))
    signal = re.search(r'Command terminated by signal\s+(\d+)',text)
    if signal:
        row['status'] = 'terminated_by_signal'
        row['issue'] = 'signal '+signal.group(1)
    elif exits and any(n != 0 for n in exits):
        row['status'] = 'nonzero_exit'
    elif not exits:
        row['status'] = 'missing_exit_status'
    elif not peaks:
        row['status'] = 'missing_memory'
    elif not row['selection_complete']:
        row['status'] = 'missing_selection_completion'
    else:
        row['status'] = 'ok'
    return row


def percentile(values, q):
    values = sorted(values)
    position = (len(values)-1)*q
    low, high = math.floor(position), math.ceil(position)
    return values[low] + (values[high]-values[low])*(position-low)


def describe(rows):
    # Mean is job-weighted, not an average of playlist/sample averages.
    good = [r for r in rows if r['status']=='ok']
    result = dict(logs=len(rows), successful_measured_jobs=len(good),
                  statuses=dict(Counter(r['status'] for r in rows)))
    if good:
        values = [r['peak_rss_gib'] for r in good]
        result.update(mean_peak_GiB=statistics.mean(values), median_peak_GiB=statistics.median(values),
                      p95_peak_GiB=percentile(values,.95), max_peak_GiB=max(values), min_peak_GiB=min(values))
    return result


def write_csv(path, rows, columns):
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def collect(notes):
    items, coverage, warnings = [], [], []
    seen_files, seen_dirs = set(), set()
    for note in notes:
        sample = note.name.split('_LECuts',1)[0]
        directories, expected = note_directories(note.read_text(errors='replace'))
        if not directories:
            raise ValueError('No worker-log directories found in '+str(note))
        print('%s: found %d worker-log directories' % (sample,len(directories)),flush=True)
        for directory in directories:
            if directory in seen_dirs:
                warnings.append('Directory appears in multiple notes; counted once: '+directory)
                continue
            seen_dirs.add(directory)
            path=Path(directory)
            candidates=[]
            problem=''
            try:
                exists=path.is_dir()
                if exists:
                    candidates=sorted(p for p in path.rglob('*.log') if p.is_file())
                else:
                    problem='directory missing or unavailable'
            except OSError as e:
                exists=False
                problem=str(e)
            known=expected.get(directory,set())
            n=next(iter(known)) if len(known)==1 else None
            if len(known)>1:
                problem+=' conflicting printed job counts: '+str(sorted(known))
            if n is not None and len(candidates)!=n:
                problem+=' expected %d logs, found %d' % (n,len(candidates))
            if problem:
                warnings.append(directory+': '+problem.strip())
            coverage.append(dict(sample=sample,directory=directory,expected_jobs=n,
                                 found_logs=len(candidates),exists=exists,issue=problem.strip()))
            for file in candidates:
                if str(file) in seen_files: continue
                seen_files.add(str(file))
                items.append((sample,str(note),file))
    return items,coverage,warnings


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('notes',nargs='+',type=Path)
    parser.add_argument('--output-dir',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=8)
    args=parser.parse_args()
    if args.workers<1: parser.error('--workers must be positive')
    if args.output_dir.exists() and any(args.output_dir.iterdir()):
        parser.error('--output-dir must be absent or empty')
    items,coverage,warnings=collect(args.notes)
    print('Reading %d distinct worker logs...' % len(items),flush=True)
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        rows=list(executor.map(read_job,items))
    groups=defaultdict(list)
    playlists=defaultdict(list)
    for row in rows:
        groups[(row['sample'],row['mode'])].append(row)
        playlists[(row['sample'],row['mode'],row['playlist'])].append(row)
    summary=dict(notes=[str(p) for p in args.notes],
                 definition='Distribution of per-job peak RSS; successful jobs require exit 0 and selection completion. GNU time kbytes interpreted as KiB.',
                 overall=describe(rows),mc_combined=describe([r for r in rows if r['mode']=='mc']),
                 groups=[dict(sample=s,mode=m,**describe(rs)) for (s,m),rs in sorted(groups.items())],
                 directory_coverage=coverage,warnings=warnings,
                 largest_successful_jobs=sorted([r for r in rows if r['status']=='ok'],
                                                key=lambda r:r['peak_rss_kib'],reverse=True)[:10])
    lines=['Memory summary: distribution of per-job peak RSS, in GiB.',
           'Averages below include only logs with exit 0, memory measurement and selection completion.',
           '', '%-22s %-7s %7s %9s %9s %9s %9s' % ('Sample','Mode','Jobs','Mean','Median','P95','Maximum')]
    display=summary['groups']+[dict(sample='COMBINED',mode='mc',**summary['mc_combined'])]
    for group in display:
        if group['successful_measured_jobs']:
            lines.append('%-22s %-7s %7d %9.3f %9.3f %9.3f %9.3f' % (
                group['sample'],group['mode'],group['successful_measured_jobs'],
                group['mean_peak_GiB'],group['median_peak_GiB'],group['p95_peak_GiB'],group['max_peak_GiB']))
    lines+=['','Log statuses: '+json.dumps(summary['overall']['statuses'],sort_keys=True),
            'Directories: %d; distinct logs: %d' % (len(coverage),len(rows))]
    known=[c for c in coverage if c['expected_jobs'] is not None]
    lines.append('Known expected jobs: %d across %d/%d directories' %
                 (sum(c['expected_jobs'] for c in known),len(known),len(coverage)))
    lines+=['','Largest successful jobs:']
    for row in summary['largest_successful_jobs']:
        lines.append('%.3f GiB  %s  %s  %s' %
                     (row['peak_rss_gib'],row['sample'],row['mode'],row['log']))
    problems=[r for r in rows if r['status']!='ok']
    if warnings or problems:
        lines+=['','CHECK: %d directory warnings; %d failed/incomplete/unreadable logs.' % (len(warnings),len(problems))]
        lines+=warnings[:10]
        lines+=['%s: %s' % (r['status'],r['log']) for r in problems[:10]]
        lines+=['See directories.csv and per_job.csv for all details.']
    args.output_dir.mkdir(parents=True,exist_ok=True)
    columns=['sample','mode','playlist','status','peak_rss_kib','peak_rss_mib','peak_rss_gib',
             'exit_status','selection_complete','memory_records','log','note','issue']
    write_csv(args.output_dir/'per_job.csv',rows,columns)
    write_csv(args.output_dir/'directories.csv',coverage,
              ['sample','directory','expected_jobs','found_logs','exists','issue'])
    (args.output_dir/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    text='\n'.join(lines)+'\n'
    (args.output_dir/'summary.txt').write_text(text)
    print('\n'+text,flush=True)
    print('Reports:',args.output_dir,flush=True)


if __name__=='__main__':main()
