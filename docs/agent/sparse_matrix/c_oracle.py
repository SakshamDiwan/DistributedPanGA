"""Compile unmodified C merge bodies, compare raw N/C seed multisets.

Upstream source is optional and must match the pinned SHA256. No network calls.
Temporary executables and generated C are automatically deleted.
"""
import argparse
from collections import Counter
import hashlib
from pathlib import Path
import subprocess
import tempfile
from prototype import Occurrence, seed_multiset, worked_example
from test_prototype import synthetic_cases

UPSTREAM_COMMIT = '178afcbba2f79abc1686e3bd2b8a916969467e83'
UPSTREAM_SHA256 = '4a25158b00308fff6e12fbd443f9e17355b0ff2bc4c97da71f53caa4c970c479'
HERE = Path(__file__).resolve().parent


def body(path):
    text = path.read_text()
    start = text.index('void *new_self_merge_thread(void *args)')
    # All body closing braces except the function terminator are indented.
    return text[start:text.index('\n}\n',start)+3]


def cases():
    example = worked_example()
    named = [(example,f) for f in (0,1,2,3,4,10,100)]
    named += [([],10), (example[:1],10),
              ([Occurrence('A'*40,10,1)]*3,4),
              ([Occurrence('A'*40,10,1,mask=40),Occurrence('A'*40,20,2)],3)]
    # Exactly f occurrences, all four strand combinations, 12/39/40 LCPs.
    for f in (2,3,10,100):
        named.append(([Occurrence('A'*40,i,i,i%2) for i in range(f)],f))
        named.append(([Occurrence('A'*40,i,i,i%2) for i in range(f-1)],f))
    for d in (11,12,13,39,40):
        w = 'A'*d + ('C'+'A'*(39-d) if d<40 else '')
        for a in (0,1):
            for b in (0,1):
                named.append(([Occurrence('A'*40,2**32-1,299,a),
                               Occurrence(w,0,1,b)],3))
    for o,f in named:
        for soft in (False,True): yield o,f,soft
    for o,f,_ in synthetic_cases():
        for soft in (False,True): yield o,f,soft


def compare(source, upstream=False, compiler='cc'):
    all_cases = list(cases())
    inputs=[]
    for o,f,soft in all_cases:
        inputs.append(f'{len(o)} {f} {int(soft)}\n')
        for a in sorted(o,key=lambda x:x.word):
            inputs.append(f'{a.word} {a.position} {a.contig} {a.strand} {a.mask}\n')
    with tempfile.TemporaryDirectory(prefix='pga-merge-oracle-') as temp:
        cfile=Path(temp)/'oracle.c'; binary=Path(temp)/'oracle'
        shim=(HERE/'oracle_shim.c').read_text()
        cfile.write_text(shim.replace('/* INSERT_MERGE_BODY */',body(source)))
        command=[compiler,'-std=gnu11','-O1','-g','-fsanitize=address,undefined',
                 '-fno-omit-frame-pointer',str(cfile),'-o',str(binary)]
        if upstream: command.insert(1,'-DUPSTREAM')
        subprocess.run(command,check=True,capture_output=True,text=True)
        run=subprocess.run([str(binary)],input=''.join(inputs),capture_output=True,text=True,check=True)
    if run.stderr: raise AssertionError(run.stderr)
    chunks=run.stdout.split('END\n')
    assert len(chunks)==len(all_cases)+1 and chunks[-1]=='', 'native case count differs'
    total=0
    for index, ((o,f,soft),chunk) in enumerate(zip(all_cases,chunks)):
        got=Counter(tuple(line.split()) for line in chunk.splitlines())
        expected=seed_multiset(o,f,soft)
        assert got==expected, (index,f,soft,'extra',got-expected,'missing',expected-got)
        total+=sum(got.values())
    digest=hashlib.sha256(source.read_bytes()).hexdigest()
    print(f'{source.name}: {len(all_cases)} cases, {total} raw records MATCH; ASan/UBSan clean; sha256={digest}')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--pipeline',type=Path,default=HERE.parents[2]/'src/fastga_pipeline.c')
    p.add_argument('--upstream',type=Path)
    p.add_argument('--cc',default='gcc',help='ordinary C compiler; no MPI needed')
    args=p.parse_args()
    compare(args.pipeline,compiler=args.cc)
    if args.upstream:
        digest=hashlib.sha256(args.upstream.read_bytes()).hexdigest()
        if digest!=UPSTREAM_SHA256: raise ValueError('upstream source hash does not match pinned revision')
        compare(args.upstream,True,args.cc)


if __name__=='__main__': main()
