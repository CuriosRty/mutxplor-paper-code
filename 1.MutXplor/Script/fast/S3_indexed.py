"""Optional reuse of the two background references for BIB S2 JSON only.
Run with --build --cache DIR --edit FILE --pon FILE once. Then use
--cache DIR and all ordinary S3 options. Hash all sources and payloads on use.
"""
import argparse, os, sys, hashlib, tempfile, json
from pathlib import Path
from array import array
from collections import defaultdict
import numpy as np
import S3_exact as s3

BITS = {'A':1,'C':2,'G':4,'T':8}

def digest(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''):
            h.update(chunk)
    return h.hexdigest()

def sources(edit,pon):
    return {k:[digest(p),str(p).endswith('.gz')] for k,p in [('edit',edit),('pon',pon)]}

def build(folder,edit,pon):
    hashes=sources(edit,pon)
    folder.mkdir(parents=True,exist_ok=False)
    data=folder/'sites.bin'
    meta={'schema':1,'sources':hashes,'tables':{}}
    with data.open('xb') as f:
        for k,path in [('edit',edit),('pon',pon)]:
            bins=defaultdict(lambda:array('I' if k=='edit' else 'Q'))
            with s3.open_text_file(path) as ref:
                for line in ref:
                    if line.startswith('#'): continue
                    if k=='edit':
                        chrom,pos=line.strip().split('\t',2)[:2]
                    else:
                        chrom,pos,_,refbase,alts=line.strip().split('\t',5)[:5]
                    # int(pos0)+1 in S3 is always printed in canonical decimal form.
                    if not pos.isascii() or not pos.isdecimal() or (len(pos)>1 and pos[0]=='0'):
                        continue
                    p=int(pos)
                    if p>0xffffffff: continue
                    if k=='edit':
                        bins[chrom].append(p)
                    else:
                        mask=BITS.get(refbase,0)
                        for alt in alts.split(','): mask |= BITS.get(alt,0)
                        if mask: bins[chrom].append((p<<4)|mask)
            table=meta['tables'][k]={}
            for chrom,values in bins.items():
                x=np.asarray(values,dtype='<u4' if k=='edit' else '<u8')
                x.sort()
                table[chrom]=[f.tell(),len(x)]
                x.tofile(f)
            print(k,sum(len(x) for x in bins.values()),'indexed entries')
            del bins
    if sources(edit,pon)!=hashes: raise ValueError('Source reference changed during build')
    meta['payload']=digest(data)
    body=json.dumps(meta,sort_keys=True).encode()
    (folder/'index.json').write_bytes(body)
    (folder/'index.sha256').write_text(hashlib.sha256(body).hexdigest())

def read_index(folder,edit,pon):
    body=(folder/'index.json').read_bytes()
    if hashlib.sha256(body).hexdigest()!=(folder/'index.sha256').read_text().strip():
        raise ValueError('Index metadata checksum mismatch')
    meta=json.loads(body)
    if (meta['schema']!=1 or meta['sources']!=sources(edit,pon) or
        meta['payload']!=digest(folder/'sites.bin')):
        raise ValueError('Reference or index checksum mismatch. Rebuild in a new directory.')
    return meta['tables']

def select(folder,tables,sites,tmp):
    # Project only tests literal A/C/G/T membership. Recreate exactly those
    # exclusions in two small text tables, then reuse the ordinary filter.
    edit,pon = tmp/'edit.tsv',tmp/'pon.vcf'
    with edit.open('w') as ef,pon.open('w') as pf:
        for chrom,positions in sites.items():
            p=np.array(list(positions),dtype='<u8')
            if chrom in tables['edit']:
                offset,n=tables['edit'][chrom]
                a=np.memmap(folder/'sites.bin',dtype='<u4',offset=offset,mode='r',shape=(n,))
                hits=a.searchsorted(p,side='right')>a.searchsorted(p,side='left')
                for val in p[hits]: ef.write(f'{chrom}\t{val}\n')
            if chrom in tables['pon']:
                offset,n=tables['pon'][chrom]
                a=np.memmap(folder/'sites.bin',dtype='<u8',offset=offset,mode='r',shape=(n,))
                lo=a.searchsorted(p<<4)
                hi=a.searchsorted((p+1)<<4)
                for i in np.flatnonzero(hi>lo):
                    mask=int(np.bitwise_or.reduce(a[lo[i]:hi[i]]))&15
                    alleles=[base for base,bit in BITS.items() if bit&mask]
                    pf.write(f"{chrom}\t{p[i]}\t.\t{alleles[0]}\t{','.join(alleles)}\n")
    return str(edit),str(pon)

def main():
    parser=argparse.ArgumentParser(add_help=False,allow_abbrev=False)
    parser.add_argument('--cache',type=Path,required=True)
    parser.add_argument('--build',action='store_true')
    known,other=parser.parse_known_args()
    if known.build:
        parser.add_argument('--edit',required=True)
        parser.add_argument('--pon',required=True)
        opt=parser.parse_args()
        build(opt.cache,opt.edit,opt.pon)
        return
    sys.argv=[sys.argv[0]]+other
    args=s3.make_arg_parser()
    tables=read_index(known.cache,args.edit,args.pon)
    rows,sites=s3.read_candidates(args.inn,args.vccmin,args.vdpmin)
    print(f'[Filter] kept {len(rows)} records after VCC/VDP thresholding')
    if any(r[-1] not in BITS or not 0<=int(r[-2])<=0xffffffff for r in rows):
        df=s3.filter_candidates(rows,sites,args.edit,args.pon)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            edit,pon=select(known.cache,tables,sites,Path(tmp))
            df=s3.filter_candidates(rows,sites,edit,pon)
    del rows,sites
    s3.write_csv_and_analyze_data(df,args.out,args.triple)

if __name__=='__main__': main()
