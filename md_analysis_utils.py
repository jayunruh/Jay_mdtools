import numpy as np
import pandas as pd
import MDAnalysis as mda
import io
#for local import (can comment out if pdbtools is installed with pip)
import sys
sys.path.append('../pdbtools/')
import jpdbtools2 as jpt

def readXvg(fname):
    '''
    reads an xmgrace plotting file
    the header has # comment lines and @metadata lines
    rest of the file is whitespace delimited
    '''
    with open(fname) as f:
        lines=f.readlines()
    lines=[line.strip() for line in lines]
    vals=[]
    for i in range(len(lines)):
        if(lines[i].startswith('#') or lines[i].startswith('@')):
            if('xaxis' in lines[i]):
                xlabel=lines[i].split('"')[-2]
            if('yaxis' in lines[i]):
                ylabel=lines[i].split('"')[-2]
        else:
            sline=lines[i].split()
            vline=[]
            for j in range(len(sline)):
                try:
                    vline.append(float(sline[j]))
                except ValueError:
                    vline.append(np.nan)
            vals.append(vline)
    return xlabel,ylabel,np.array(vals)

def getgrodf(fpath):
    '''
    reads a gromacs gro file into a pdbdf
    note this has the non-standard velocity (vx) values
    '''
    with open(fpath) as f:
        lines=f.readlines()
    lines=[line[:-1] for line in lines]
    title=lines[0]
    natoms=int(lines[1].strip())
    if(natoms>(len(lines)-3)):
        print(natoms,'in header but',(len(lines)-3),'in file')
        natoms=(len(lines)-3)
    if(natoms<(len(lines)-3)):
        print(natoms,'in header but',(len(lines)-3),'in file')
    adicts=[]
    for i in range(2,natoms+2):
        resnum=int(lines[i][:5].strip())
        resname=lines[i][5:10].strip()
        aname=lines[i][10:15].strip()
        anum=int(lines[i][15:20].strip())
        x=float(lines[i][20:28].strip())
        y=float(lines[i][28:36].strip())
        z=float(lines[i][36:44].strip())
        try:
            vx=float(lines[i][44:52].strip())
            vy=float(lines[i][52:60].strip())
            vz=float(lines[i][60:68].strip())
        except ValueError:
            vx=0.0
            vy=0.0
            vz=0.0
        elem=aname[0]
        if(aname=='NA'):
            elem='NA'
        adict={'type':'ATOM','atom':anum,'atype':aname,'resname':resname,'chain':'A','residue':resnum,
            'x':x,'y':y,'z':z,'vx':vx,'vy':vy,'vz':vz,'unk':1.0,'temp':0.0,'element':elem}
        adicts.append(adict)
    if(lines[-1].startswith(' ')):
        boxx=float(lines[-1][:10].strip())
        boxy=float(lines[-1][10:20].strip())
        boxz=float(lines[-1][20:30].strip())
    else:
        tsplit=lines[-1].strip().split()
        boxx,boxy,boxz=float(tsplit[0]),float(tsplit[1]),float(tsplit[2])
    return pd.DataFrame(adicts),title,natoms,[boxx,boxy,boxz]

def writegrodf(pdbdf,fname=None,title='Protein in water',box=[-1,-1,-1]):
    '''
    writes a pdbdf as a gromacs gro file
    '''
    natoms=len(pdbdf)
    outlines=[title+'\n']
    outlines.append(str(natoms)+'\n')
    for i in range(len(pdbdf)):
        row=pdbdf.iloc[i]
        outrow=f"{row['residue']:>5}{row['resname']:<5}{row['atype']:>5}{row['atom']:>5}"
        outrow+=f"{row['x']:>8.3f}{row['y']:>8.3f}{row['z']:>8.3f}"
        if('vx' in pdbdf.columns):
            outrow+=f"{row['vx']:>8.3f}{row['vy']:>8.3f}{row['vz']:>8.3f}"
        outlines.append(outrow+'\n')
    outlines.append(f"{box[0]:>10.5f}{box[1]:>10.5f}{box[2]:>10.5f}\n")
    outstr=''.join(outlines)

    if(fname is not None):
        with open(fname,'w') as f:
            f.write(outstr)

    return outstr

def findIncSegments(arr):
    '''
    finds the increasing segments of an array (regions over which the values are increasing)
    return an array with indices of the segment (0,0,0,...,1,1,1,...)
    '''
    dval=arr[1:]-arr[:-1]
    droplocs=np.where(dval<0)[0]
    seglens=[droplocs[i]-droplocs[i-1] for i in range(1,len(droplocs))]
    seglens=[droplocs[0]+1]+seglens+[len(arr)-droplocs[-1]-1]
    idxs=np.concatenate([np.full(seglens[i],i) for i in range(len(seglens))])
    return idxs

def assignChains(pdbdf):
    '''
    often pdb files do not have increasing chain IDs because gro files do not have them
    this function assigns increasing chain IDs to the pdbdf
    '''
    chainids=['A','B','C','D','E','F','G','H','I','J','K','L','M','N','O','P','Q','R','S','T','U','V','W','X','Y','Z']
    segidxs=findIncSegments(pdbdf['residue'].values)
    pdbdf['chain']=np.array([chainids[i] for i in segidxs])
    return pdbdf

def getEDRVals(fname,key='Potential'):
    '''
    uses the mdanalysis library to get measurements (like potential) from edr files
    '''
    vals=mda.auxiliary.EDR.EDRReader(fname).get_data(key)[key]
    return vals

def atoms2pdbdf(atoms: mda.core.groups.AtomGroup):
    '''
    convert an mdanalysis atom group to a pdbdf
    '''
    adicts=[]
    for atom in atoms:
        pos=atom.position
        if(hasattr(atom,'record_type')):
            record_type=atom.record_type
        elif(atom.resname=='SOL' or atom.name=='NA' or atom.name=='CL' or atom.resname=='HEM' or atom.resname=='LIG'):
            record_type='HETATM'
        else:
            record_type='ATOM'
        if(hasattr(atom,'chainID')):
            chainID=atom.chainID
        else:
            chainID='A'
        if(hasattr(atom,'tempfactor')):
            tempfactor=atom.tempfactor
        else:
            tempfactor=0.0
        if(hasattr(atom,'element')):
            element=atom.element
        elif(atom.name=='NA' or atom.name=='CL'):
            element=atom.name
        else:
            element=atom.name[0]
        adict={'type':record_type,'atom':atom.id,'atype':atom.name,'resname':atom.resname,
               'chain':chainID,'residue':atom.resid+1,
               'x':pos[0],'y':pos[1],'z':pos[2],
               'unk':1.0,'temp':tempfactor,'element':element}
        adicts.append(adict)
    pd.DataFrame(adicts)
    return pd.DataFrame(adicts)

def traj2pdbdfs(agroup: mda.core.groups.UpdatingAtomGroup):
    '''
    converts an updating atom group to a list of pdbdfs
    returns the pdbdf list and a list of frame time stamps
    '''
    pdbdfs=[]
    times=[]
    for ts in agroup.universe.trajectory:
        print('converting time step',ts.time)
        pdbdf=atoms2pdbdf(agroup.atoms)
        pdbdfs.append(pdbdf)
        times.append(ts.time)
    return pdbdfs,times

def pdbdf2universe(pdbdf):
    '''
    converts a pdbdf to an MDAnalysis universe
    '''
    #resdf=jpt.getCA(pdbdf)
    resdf=pdbdf.groupby(['residue','chain']).agg('first').sort_values('atom').reset_index()
    nresidues=len(resdf)
    u=mda.Universe.empty(len(pdbdf),nresidues,atom_resindex=list(range(nresidues)),trajectory=True)
    u.add_TopologyAttr('name',pdbdf['atype'].values)
    u.add_TopologyAttr('resname',resdf['resname'].values)
    u.atoms.positions=pdbdf[['x','y','z']].values
    return u

def pdbdfs2traj(pdbdfs):
    '''
    converts a list of pdbdfs to a trajectory universe
    '''
    u=mda.Universe(io.StringIO(jpt.writepdbdf(pdbdfs[0])),format='PDB')
    #u=pdbdf2universe(pdbdfs[0])
    coords=np.array([pdbdf[['x','y','z']].values for pdbdf in pdbdfs])
    u.load_new(coords,format=mda.coordinates.memory.MemoryReader)
    return u

def writeTraj(u,topfile,trajfile):
    '''
    writes a universe to a trajectory file
    '''
    #atoms=u.select_atoms('all',updating=True)
    atoms=u.select_atoms('all')
    atoms.write(topfile)
    with mda.Writer(trajfile,n_atoms=len(u.atoms)) as w:
        for ts in u.trajectory:
            w.write(atoms)
    return

def targetRMSD(pdbdfs,refchain='A',rmsdchain='B'):
    '''
    gets the temporal rmsd for chain B with chain A aligned
    returns the rmsds and the chain A aligned pdbdfs
    '''
    refdf=jpt.getCA(pdbdfs[0])
    refcdf=refdf[refdf['chain']==refchain]
    refrdf=refdf[refdf['chain']==rmsdchain]
    rmsds=[]
    aligndfs=[]
    for i in range(len(pdbdfs)):
        qdf=jpt.getCA(pdbdfs[i])
        qcdf=qdf[qdf['chain']==refchain]
        #start by aligning the reference chains
        _,_,trans,_,com1,com2=jpt.alignRMSD(refcdf,qcdf)
        #now transform the query backbone
        #transqdf=jpt.transformpdbdf(qdf,com2,trans,com1)
        transdf=jpt.transformpdbdf(pdbdfs[i],com2,trans,com1)
        aligndfs.append(transdf)
        transqdf=jpt.getCA(transdf)
        transrdf=transqdf[transqdf['chain']==rmsdchain]
        #now measure the rmsd of the transformed df
        rmsd=jpt.getRMSD(refrdf,transrdf)
        rmsds.append(rmsd)
    return np.array(rmsds),aligndfs

def trajRMSD(pdbdfs):
    '''
    gets the temporal rmsd for the entire structure
    returns the rmsds and the aligned pdbdfs
    '''
    refdf=jpt.getCA(pdbdfs[0])
    rmsds=[]
    aligndfs=[]
    for i in range(len(pdbdfs)):
        qdf=jpt.getCA(pdbdfs[i])
        #start by aligning the reference chains
        _,_,trans,rmsd,com1,com2=jpt.alignRMSD(refdf,qdf)
        #now transform the query
        transdf=jpt.transformpdbdf(pdbdfs[i],com2,trans,com1)
        aligndfs.append(transdf)
        transqdf=jpt.getCA(transdf)
        #now measure the rmsd of the transformed df
        rmsds.append(rmsd)
    return np.array(rmsds),aligndfs
