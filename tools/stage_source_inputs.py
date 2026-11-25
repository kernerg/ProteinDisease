#!/usr/bin/env python3
"""Install authorized inputs inside SourceData without changing existing inputs.

Run on a compute node for large UKB exports. A JSON recipe lists original
locations and relative destinations. Existing destination files are checked,
never overwritten. Hard links avoid duplicating immutable files when possible;
a byte-for-byte copy is used across filesystems. No participant records print.
"""
import argparse,hashlib,json,os,pathlib,shutil,stat

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument('recipe');p.add_argument('source_root');p.add_argument('--receipt',required=True);a=p.parse_args()
    if not os.environ.get('SLURM_JOB_ID') and os.environ.get('PD_ALLOW_LOCAL_TESTS')!='1':p.error('Use a SLURM compute allocation.')
    root=pathlib.Path(a.source_root).resolve();rows=json.loads(pathlib.Path(a.recipe).read_text());receipts=[]
    for x in rows:
        src=pathlib.Path(x['source']).resolve(strict=True);rel=pathlib.PurePosixPath(x['destination'])
        if rel.is_absolute() or '..' in rel.parts:raise ValueError('Destination must be inside SourceData.')
        dst=root.joinpath(*rel.parts);dst.parent.mkdir(parents=True,exist_ok=True)
        if os.path.commonpath([str(dst.parent.resolve()),str(root)])!=str(root):raise ValueError('Destination directory escapes SourceData.')
        if dst.is_symlink():raise ValueError('An external symlink is not a self-contained source file: '+str(dst))
        if dst.exists():
            if dst.stat().st_size!=src.stat().st_size:raise ValueError('Existing source input differs; refusing overwrite: '+str(dst))
            if os.path.samefile(src,dst):digest=sha(src)
            else:
                digest=sha(src)
                if sha(dst)!=digest:raise ValueError('Existing source input hash differs: '+str(dst))
            method='verified existing'
        else:
            tmp=dst.with_name(dst.name+'.incoming-'+str(os.getpid()))
            try:
                try:os.link(src,tmp);method='hard link'
                except OSError:shutil.copy2(src,tmp);method='copy'
                digest=sha(tmp)
                # Install without replacing an input created concurrently.
                os.link(tmp,dst);tmp.unlink()
            finally:
                if tmp.exists():tmp.unlink()
        receipts.append(dict(source=str(src),destination=str(dst),bytes=dst.stat().st_size,sha256=digest,method=method))
    path=pathlib.Path(a.receipt);path.parent.mkdir(parents=True,exist_ok=True);path.write_text(json.dumps(receipts,indent=2))
    print('Verified',len(receipts),'source files; no existing inputs overwritten.')
if __name__=='__main__':main()
