"""Strict file comparison of BIB and fast runs. Run with two fresh output roots and one sample ID."""
from pathlib import Path
import argparse, hashlib, json

def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as stream:
        for chunk in iter(lambda:stream.read(1<<20),b''):
            h.update(chunk)
    return h.hexdigest()

def report(p):
    lines=p.read_bytes().splitlines(keepends=True)
    if len(lines)!=2: raise ValueError('Missing or malformed filter report')
    keys=lines[0].rstrip(b'\r\n').split(b'\t')
    values=lines[1].split(b'\t')
    if len(values)!=len(keys): raise ValueError('Incomplete filter report')
    idx=keys.index(b'Total_time')
    float(values[idx])
    values[idx]=b'<elapsed>'
    return hashlib.sha256(lines[0]+b'\t'.join(values)).hexdigest()

def compare(a,b,name,last):
    if a.resolve()==b.resolve(): raise ValueError('Inputs must be separate runs')
    files=[f'Step1/{name}.filtered.bam',f'Step1/{name}.filtered.bam.bai',f'Step1/{name}.report.txt',
           f'Step2/{name}_ref.json',f'Step2/{name}_Tumor_Mut01.json']
    shards=[{str(p.relative_to(folder)) for p in (folder/'Step2tmp').glob('*.json')} for folder in [a,b]]
    if not shards[0] or shards[0]!=shards[1]: raise ValueError('Missing or unexpected Step2tmp JSON files')
    files+=sorted(shards[0])
    if last>=3: files+=[f'Step3/{name}_Final.csv']
    if last==4: files+=['Step4/all_predictions.csv','Step4/predicted_mutations.csv']
    errors=[]
    for file in files:
        get=report if file.endswith('.report.txt') else digest
        left,right=get(a/file),get(b/file)
        if left!=right: errors.append(file)
        print(json.dumps([file,left,right]))
    if errors: raise SystemExit('DIFFERENT: '+', '.join(errors))
    print(f'PASS {len(files)} files. Only Total_time in the S1 report is excluded.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('baseline',type=Path)
    p.add_argument('candidate',type=Path)
    p.add_argument('sample')
    p.add_argument('--through',type=int,choices=[2,3,4],default=4)
    a=p.parse_args()
    compare(a.baseline,a.candidate,a.sample,a.through)
