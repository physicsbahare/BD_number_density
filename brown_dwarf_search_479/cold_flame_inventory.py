"""Read-only local Flame Skimmer release inventory. No survey I/O/downloads.

Read small text/table headers, archive directory entries and official notebook
source. Do not extract archives, execute notebooks, or inspect every spectrum.
Output is a compact schema/provenance report, not a scientific prediction.
"""
import argparse, json, os, re, socket, zipfile, tarfile, io
from pathlib import Path
from collections import Counter

INTEREST=re.compile(r'photometr|evolut|cooling|isochron|isomass|track|readme|using.flame|flame.skimmer.*\.(?:zip|tar|tgz|ipynb)$',re.I)
TABLE=re.compile(r'\.(?:txt|dat|csv|tsv|ecsv|out|md|py|ipynb|fits|nc|h5|hdf5|parquet|npz)$',re.I)
SPECTRUM=re.compile(r'(?:spectra_|spectrum_|ptprofile_|chemistry_)',re.I)
MAX_HEAD=32768
MAX_SAMPLES=100

def sample(name, data):
    if name.lower().endswith('.ipynb'):
        try:
            n=json.loads(data.decode('utf-8'))
            cells=[]
            for i,c in enumerate(n.get('cells',[])):
                src=''.join(c.get('source',[]))
                if re.search(r'photometr|evolut|radius|mass|age|abmag|vega|f444w|logg|units',src,re.I):
                    cells.append({'cell':i,'type':c.get('cell_type'),'source':src[:6000]})
            return {'notebook_cells':cells[:30]}
        except Exception as e:return {'notebook_error':str(e)}
    if name.lower().endswith(('.nc','.fits','.h5','.hdf5','.npz','.parquet')):
        return {'binary_header_hex':data[:48].hex(),'note':'binary file; schema for standalone files inspected separately'}
    lines=data.decode('utf-8',errors='replace').splitlines()
    return {'first_lines':[x[:2000] for x in lines[:22]]}

def binary_schema(p):
    try:
        if p.suffix.lower()=='.nc':
            import xarray as xr
            with xr.open_dataset(p,decode_cf=False) as d:
                return {'dimensions':dict(d.sizes),'attrs':{k:str(v)[:500] for k,v in d.attrs.items()},'variables':{k:{'dims':v.dims,'shape':v.shape,'dtype':str(v.dtype),'attrs':{a:str(b)[:500] for a,b in v.attrs.items()}} for k,v in d.variables.items()}}
        if p.suffix.lower()=='.fits':
            from astropy.io import fits
            with fits.open(p,memmap=True,lazy_load_hdus=True) as h:
                return {'hdus':[{'name':x.name,'header':{k:str(v)[:500] for k,v in x.header.items() if k.startswith(('NAXIS','TTYPE','TUNIT','TFORM')) or k in ('BUNIT','EXTNAME','BITPIX')}} for x in h]}
        if p.suffix.lower() in ('.h5','.hdf5'):
            import h5py
            with h5py.File(p,'r') as f:
                out={}
                def visitor(name,obj):
                    if isinstance(obj,h5py.Dataset):out[name]={'shape':obj.shape,'dtype':str(obj.dtype),'attrs':{k:str(v)[:500] for k,v in obj.attrs.items()}}
                f.visititems(visitor)
                return {'datasets':out}
        if p.suffix.lower()=='.npz':
            with zipfile.ZipFile(p) as z:return {'members':z.namelist()[:100]}
    except Exception as e:return {'schema_error':repr(e)}
    return {}

def archive(p):
    out={'members_sample':[],'table_samples':[]}
    def keep(name):
        return TABLE.search(name) and (INTEREST.search(name) or re.search(r'photometr|evolut|cooling',p.name,re.I)) and not SPECTRUM.search(Path(name).name)
    if zipfile.is_zipfile(p):
        with zipfile.ZipFile(p) as z:
            members=z.infolist();out['members_total']=len(members)
            out['members_sample']=[{'name':m.filename,'bytes':m.file_size} for m in members[:80]]
            for m in members:
                if len(out['table_samples'])>=40:break
                if m.is_dir() or not keep(m.filename):continue
                limit=2*1024**2 if m.filename.endswith('.ipynb') else MAX_HEAD
                with z.open(m) as f:data=f.read(limit)
                out['table_samples'].append({'name':m.filename,'bytes':m.file_size,**sample(m.filename,data)})
    else:
        # Do not decompress or traverse large compressed tar archives merely
        # to inspect names. Official compact ZIPs/extracted files preferred.
        out['note']='non-ZIP archive recorded only; no tar decompression'
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,action='append',required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    roots=[x.resolve() for x in a.root]
    report={'status':'SCHEMA_INVENTORY_ONLY','host':socket.gethostname(),'roots':[str(x) for x in roots],'candidates':[],'extensions':{},'missing_roots':[],'total_candidate_files':0,'skipped_samples':0,'errors':[]}
    ext=Counter();seen=set()
    for root in roots:
        if not root.is_dir():report['missing_roots'].append(str(root));continue
        for dp,dn,fn in os.walk(root,followlinks=False):
            dn[:]=sorted(d for d in dn if d not in ('.git','__pycache__','.ipynb_checkpoints'))
            for name in sorted(fn):
                path=Path(dp)/name;low=str(path).lower()
                # Allow generic names within a Flame Skimmer tree, but
                # prioritize evolution/photometry/official docs, not spectra.
                flame=bool(re.search(r'flame.?skimmer',low))
                if not (flame or INTEREST.search(name)):continue
                ext[path.suffix.lower()]+=1
                if SPECTRUM.search(name) or not (INTEREST.search(name) or (flame and INTEREST.search(str(path.parent)) and TABLE.search(name))):continue
                if not flame and not re.search(r'flame|skimmer|photometry_tables|evolution_lookup',name,re.I):continue
                try:
                    real=path.resolve()
                    if real in seen:continue
                    seen.add(real);st=path.stat();report['total_candidate_files']+=1
                    if len(report['candidates'])>=MAX_SAMPLES:
                        report['skipped_samples']+=1;continue
                    row={'path':str(path),'bytes':st.st_size,'mtime_ns':st.st_mtime_ns}
                    if name.lower().endswith(('.zip','.tar','.tar.gz','.tgz','.tar.bz2','.tar.xz')):
                        row.update(archive(path))
                    elif TABLE.search(name):
                        limit=2*1024**2 if name.endswith('.ipynb') else MAX_HEAD
                        with path.open('rb') as f:row.update(sample(name,f.read(limit)))
                        row.update(binary_schema(path))
                    report['candidates'].append(row)
                except Exception as e:report['errors'].append({'path':str(path),'error':repr(e)})
    report['extensions']=dict(ext)
    report['note']='No guessed units, no model evaluation. Return this JSON for explicit release-to-canonical mapping. If no candidates, provide exact Flame Skimmer directory.'
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with a.out.open('x') as f:json.dump(report,f,indent=2,default=str)
    print('DONE',a.out,'candidates',len(report['candidates']),'errors',len(report['errors']),flush=True)

if __name__=='__main__':main()
