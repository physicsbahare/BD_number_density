"""Read-only inventory; no survey pixels are loaded or changed."""
import argparse, importlib.util, json, os, pathlib, shutil, socket, sys

BANDS=('F115W','F150W','F277W','F444W')
NAMES=['cosmos_F444W_v13_catalog_v1.fits','psf_F444W_003.fits',
       'F444W_psf_matched_F444W_SCI_v13_bkgsub.fits',
       'F444W_psf_matched_F444W_WHT_v13.fits']
NAMES += [f'{b}_psf_matched_F444W_{kind}_v13.fits' for b in BANDS for kind in ('SCI','ERR')]
PROJECT_NAMES={'JWST_photometry_v13_F444W_detection_NTHU.ipynb',
    '02_primary_479_F115W_ge2_F444W_gt5.csv',
    '02_479_v13_COSMOS2025_sersic_Re_crossmatch_NO_CUT.csv',
    'candidates_primary_479_NO_CUT.csv'}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project',type=pathlib.Path,required=True)
    p.add_argument('--data-root',type=pathlib.Path,action='append',required=True)
    p.add_argument('--out',type=pathlib.Path,required=True)
    a=p.parse_args(); found={n:[] for n in NAMES}; project=[]
    modules={m:bool(importlib.util.find_spec(m)) for m in ('numpy','scipy','astropy','sep','photutils','pandas')}
    for root in a.data_root:
        if not root.is_dir(): continue
        for path,dirs,files in os.walk(root,followlinks=False):
            dirs[:]=[d for d in dirs if d not in {'.git','__pycache__'}]
            for n in set(files).intersection(found): found[n].append(str(pathlib.Path(path,n)))
    if a.project.is_dir():
        for path,dirs,files in os.walk(a.project,followlinks=False):
            dirs[:]=[d for d in dirs if d not in {'.git','__pycache__','.venv'}]
            for n in files:
                if n in PROJECT_NAMES or (n.endswith(('.py','.ipynb','.md','.json')) and any(k in n.lower() for k in ('step_03','step03','selection','data_structure','manifest','injection'))):
                    project.append(str(pathlib.Path(path,n)))
    result=dict(hostname=socket.gethostname(),python=sys.executable,modules=modules,
                project_exists=a.project.is_dir(),data_roots=[str(r) for r in a.data_root],
                survey_files=found,project_candidates=sorted(project),
                disk_free_bytes=shutil.disk_usage(a.out.parent if a.out.parent.exists() else '.').free,
                physical_ram_bytes=os.sysconf('SC_PHYS_PAGES')*os.sysconf('SC_PAGE_SIZE'),
                fits_inventory={},scientific_status='NOT_VALIDATED')
    if modules['astropy']:
        from astropy.io import fits
        for path in sorted({p for paths in found.values() for p in paths}):
            try:
                with fits.open(path,memmap=True,lazy_load_hdus=True) as hd:
                    rows=[]
                    for i,h in enumerate(hd):
                        row={'hdu':i,'name':h.name,'type':type(h).__name__, 'header':{k:h.header.get(k) for k in ('NAXIS','NAXIS1','NAXIS2','BUNIT','PIXAR_SR','CTYPE1','CTYPE2','CRPIX1','CRPIX2','CRVAL1','CRVAL2','CDELT1','CDELT2','CD1_1','CD1_2','CD2_1','CD2_2','PC1_1','PC1_2','PC2_1','PC2_2','TFIELDS')}}
                        if isinstance(h,fits.BinTableHDU): row['columns']=[{'name':c.name,'format':c.format,'unit':c.unit} for c in h.columns]
                        rows.append(row)
                    result['fits_inventory'][path]={'size_bytes':os.stat(path).st_size,'hdus':rows}
            except Exception as exc: result['fits_inventory'][path]={'error':str(exc)}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with a.out.open('x') as f: json.dump(result,f,indent=2,default=str)
    print(a.out)
    if not a.project.is_dir() or any(not paths for paths in found.values()) or not modules['astropy']:
        print('BLOCKED: required paths or FITS reader missing; see inventory',file=sys.stderr); return 2
    return 0

if __name__=='__main__': sys.exit(main())
