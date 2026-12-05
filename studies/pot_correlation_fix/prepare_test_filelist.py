"""Write the same explicit subset for the uncorrected and fixed runs."""
import argparse
from pathlib import Path


def select_files(text, count):
    files = [line.strip() for line in text.splitlines()
             if line.strip() and not line.lstrip().startswith('#')]
    if not files:
        raise ValueError('Input file list is empty')
    if count == 'all':
        return files
    n = int(count)
    if n < 1 or n > len(files):
        raise ValueError(f'Requested {n} files; require 1 through {len(files)}')
    return files[:n]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    ap.add_argument('--count', default='1', help='Number of files, or all')
    a = ap.parse_args()
    files = select_files(a.input.read_text(), a.count)
    content = '\n'.join(files) + '\n'
    if a.output.exists():
        if a.output.read_text() != content:
            raise RuntimeError('Existing subset file list differs; use a fresh output directory')
    else:
        with a.output.open('x') as stream:
            stream.write(content)
    print(f'Selected {len(files)} files from {a.input}')
    print('Matched baseline/fixed file list:', a.output)
    if len(files) <= 3:
        for f in files:
            print(' ', f)


if __name__ == '__main__':
    main()
