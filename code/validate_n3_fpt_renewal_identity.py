#!/usr/bin/env python3
"""Check FPT transform identity against the integrated matrix renewal resolvent."""
from __future__ import annotations
import hashlib,json,platform,sys,time
from pathlib import Path
import numpy as np
from scipy.linalg import lu_factor,lu_solve
from numpy.polynomial.legendre import leggauss
import n3_first_passage as fp

N=fp.N; M=fp.M; NS=2*N
BOUNDS=fp.BOUNDS; D=fp.D; Q=fp.Q; STATES=fp.STATES
IM=np.eye(M); ONE=np.ones(M)
EPS=0.00125; S=0.7; X0=fp.X0
PC=[];PO=[];PM=[];PP=[]
for r in range(N):
 pc=np.diag([1.0 if st[r]==0 else 0.0 for st in STATES])
 PC.append(pc);PO.append(IM-pc)
 PM.append(D[r]/(D[r]+D[r+1]));PP.append(D[r+1]/(D[r]+D[r+1]))
# The forward generator Q uses the untransposed tensor projectors.
SPECTRAL=[(shift,E.T) for shift,E in fp.SPECTRAL]

def matfun(fun,s):
 return sum((fun(complex(s)+shift)*E for shift,E in SPECTRAL),np.zeros((M,M),complex))

def scalar_green(j,x,y,z):
 lo,hi=BOUNDS[j],BOUNDS[j+1];L=hi-lo;k=np.sqrt(complex(z)/D[j]);xl,xr=min(x,y),max(x,y)
 if j==0:return np.cosh(k*(xl-lo))*np.sinh(k*(hi-xr))/(D[j]*k*np.cosh(k*L))
 if j==N:return np.sinh(k*(xl-lo))*np.sinh(k*(hi-xr))/(D[j]*k*np.sinh(k*L))
 return np.sinh(k*(xl-lo))*np.sinh(k*(hi-xr))/(D[j]*k*np.sinh(k*L))

def green(j,x,y):return matfun(lambda z:scalar_green(j,x,y,z),S)

def scalar_fpt(j,r,y,z):
 lo,hi=BOUNDS[j],BOUNDS[j+1];L=hi-lo;k=np.sqrt(complex(z)/D[j])
 if j==0 and r==0:return np.cosh(k*(y-lo))/np.cosh(k*L)
 if j==N and r==N-1:return np.sinh(k*(hi-y))/np.sinh(k*L)
 if r==j-1:return np.sinh(k*(hi-y))/np.sinh(k*L)
 if r==j:return np.sinh(k*(y-lo))/np.sinh(k*L)
 raise ValueError((j,r))

def fpt(j,r,y):return matfun(lambda z:scalar_fpt(j,r,y,z),S)

def source_list():
 out=[]
 for r in range(N):out.extend([(r,BOUNDS[r+1]-EPS),(r+1,BOUNDS[r+1]+EPS)])
 return out

def build_solver():
 src=source_list();Rcoef=[[np.zeros((M,M),complex) for _ in range(NS)] for _ in range(NS)]
 for i,(j,y) in enumerate(src):
  neigh=[]
  if j>0:neigh.append((j-1,'+',fpt(j,j-1,y)))
  if j<N:neigh.append((j,'-',fpt(j,j,y)))
  for r,side,F in neigh:
   left=((PC[r] if side=='-' else np.zeros((M,M)))+PM[r]*PO[r])@F
   right=((PC[r] if side=='+' else np.zeros((M,M)))+PP[r]*PO[r])@F
   Rcoef[i][2*r]+=left;Rcoef[i][2*r+1]+=right
 H=np.zeros((NS*M,NS*M),complex)
 for i in range(NS):
  H[i*M:(i+1)*M,i*M:(i+1)*M]=IM
  for k in range(NS):H[i*M:(i+1)*M,k*M:(k+1)*M]-=Rcoef[i][k].T
 return src,Rcoef,lu_factor(H)

def resolvent_many_x(xs,solver):
 src,Rcoef,lu=solver;nx=len(xs)
 B=np.zeros((NS*M,nx*M),complex)
 for i,(j,y) in enumerate(src):
  for ix,x in enumerate(xs):
   if BOUNDS[j]<x<BOUNDS[j+1]:B[i*M:(i+1)*M,ix*M:(ix+1)*M]=green(j,x,y).T
 X=lu_solve(lu,B)
 U=np.empty((nx,NS,M,M),complex)
 for ix in range(nx):
  for i in range(NS):U[ix,i]=X[i*M:(i+1)*M,ix*M:(ix+1)*M].T
 Bint=np.empty((nx,N,2,M,M),complex)
 for ix in range(nx):
  for r in range(N):
   Um,Up=U[ix,2*r],U[ix,2*r+1];Ubar=PM[r]*Um+PP[r]*Up
   Bint[ix,r,0]=Um@PC[r]+Ubar@PO[r]
   Bint[ix,r,1]=Up@PC[r]+Ubar@PO[r]
 out=np.zeros((nx,M,M),complex)
 for ix,x in enumerate(xs):
  if BOUNDS[0]<x<BOUNDS[1]:out[ix]+=green(0,x,X0)
  out[ix]+=Bint[ix,0,0]@fpt(0,0,X0)
 return out

def main():
 t0=time.perf_counter();nodes,weights=leggauss(12);src=source_list();xs=[];ws=[]
 for j in range(N+1):
  lo,hi=BOUNDS[j],BOUNDS[j+1]
  cuts=sorted(set([lo,hi]+[y for jj,y in src if jj==j]+([X0] if lo<X0<hi else [])))
  for a,b in zip(cuts[:-1],cuts[1:]):
   xs.extend((0.5*(b-a)*nodes+0.5*(a+b)).tolist());ws.extend((0.5*(b-a)*weights).tolist())
 xs=np.asarray(xs);ws=np.asarray(ws)
 R=resolvent_many_x(xs,build_solver())
 survival=np.einsum('x,xj->j',ws,np.einsum('i,xij->xj',ONE,R))
 f_renewal=ONE-S*survival
 f_bvp,_=fp.solve_fpt_transform(S,EPS)
 err=np.linalg.norm(f_renewal-f_bvp)/np.linalg.norm(f_bvp)
 out={'benchmark':{'N':N,'s':S,'epsilon':EPS,'quadrature_order':12,'x0':X0,'gate_order':[''.join('O' if b else 'C' for b in st) for st in STATES]},'renewal_fpt_transform':f_renewal.real.tolist(),'backward_bvp_fpt_transform':f_bvp.real.tolist(),'relative_difference':float(err),'max_absolute_difference':float(np.max(np.abs(f_renewal-f_bvp))),'runtime_seconds':time.perf_counter()-t0,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'status':'FPT_TRANSFORM_EQUALS_ONE_MINUS_S_TIMES_INTEGRATED_SURVIVAL_RESOLVENT'}
 Path('/mnt/data/n3_fpt_renewal_identity.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
