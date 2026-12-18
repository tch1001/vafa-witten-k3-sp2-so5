/* D_n(Phi): number of colength-n subsheaves F of O^4 on A^2 at the origin with Phi(F) in F,
   Phi a constant nilpotent 4x4 matrix (Jordan type given).  Over F_p.
   Count = (1/|GL_n|) sum over commuting nilpotent (X,Y,Z) on F^n of #{f: V->F^n, Z f = f Phi,
   f(V) + XQ + YQ + ZQ = Q}.  Orbit reduction: see dcount.py.  Prints per-block sums. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned __int128 u128;
static int P;
static int md(long a){a%=P; if(a<0)a+=P; return (int)a;}
static int inv(int a){int r=1,e=P-2; long b=a; while(e){ if(e&1) r=(int)((long)r*b%P); b=b*b%P; e>>=1;} return r;}
/* rank and row-echelon in place: m rows x c cols */
static int rref(int *A,int m,int c,int *piv){
  int r=0;
  for(int j=0;j<c && r<m;j++){
    int i=r; while(i<m && A[i*c+j]==0) i++;
    if(i==m) continue;
    if(i!=r) for(int t=0;t<c;t++){int x=A[i*c+t];A[i*c+t]=A[r*c+t];A[r*c+t]=x;}
    int iv=inv(A[r*c+j]); for(int t=0;t<c;t++) A[r*c+t]=(int)((long)A[r*c+t]*iv%P);
    for(int i2=0;i2<m;i2++) if(i2!=r && A[i2*c+j]){ int f=A[i2*c+j]; for(int t=0;t<c;t++) A[i2*c+t]=md(A[i2*c+t]-(long)f*A[r*c+t]); }
    if(piv) piv[r]=j; r++;
  }
  return r;
}
/* kernel basis of m x c matrix A (destroys A). returns dim, basis in K (dim x c) */
static int kernel(int *A,int m,int c,int *K){
  int piv[64]; int r=rref(A,m,c,piv); int isp[64]={0}; for(int i=0;i<r;i++) isp[piv[i]]=1;
  int d=0;
  for(int j=0;j<c;j++) if(!isp[j]){
    for(int t=0;t<c;t++) K[d*c+t]=0; K[d*c+j]=1;
    for(int i=0;i<r;i++) K[d*c+piv[i]]=md(-(long)A[i*c+j]);
    d++;
  }
  return d;
}
static u128 qp(int e){u128 r=1; while(e-->0) r*=P; return r;}
static int N, n; static int PHI[16];
/* val for triple */
static u128 val(const int *X,const int *Y,const int *Z){
  /* S = span of columns of X,Y,Z ; work with rows of transposes */
  int Sm[27*3]; int rows=0;
  const int *M3[3]={X,Y,Z};
  for(int w=0;w<3;w++) for(int col=0;col<n;col++){ for(int i=0;i<n;i++) Sm[rows*n+i]=M3[w][i*n+col]; rows++; }
  /* annihilator of S: covectors lambda with lambda . s = 0 for all s: kernel of Sm (rows x n) */
  int Ann[9]; int tmp[81]; memcpy(tmp,Sm,sizeof(int)*rows*n);
  int k=kernel(tmp,rows,n,Ann);
  if(k==0) return 0;
  /* H: F n x 4 (entries F[i*4+a]); equations (Z F - F Phi)[i][a] = 0 */
  int nv=4*n; int E[144*1]; int Hb[12*12];
  int eq=0; static int Em[12*12];
  for(int i=0;i<n;i++) for(int a=0;a<4;a++){
    for(int t=0;t<nv;t++) Em[eq*nv+t]=0;
    for(int j=0;j<n;j++) Em[eq*nv+j*4+a]=md(Em[eq*nv+j*4+a]+Z[i*n+j]);
    for(int b=0;b<4;b++) Em[eq*nv+i*4+b]=md(Em[eq*nv+i*4+b]-PHI[b*4+a]);
    eq++;
  }
  (void)E;
  int h=kernel(Em,eq,nv,Hb);
  /* projected basis: G_l = Ann * F_l : k x 4 */
  int G[12*12];
  for(int l=0;l<h;l++) for(int r=0;r<k;r++) for(int a=0;a<4;a++){ long s=0; for(int i=0;i<n;i++) s+=(long)Ann[r*n+i]*Hb[l*nv+i*4+a]; G[l*(4*k)+r*4+a]=md(s);}
  int Gt[144]; memcpy(Gt,G,sizeof(int)*h*4*k);
  int piv[64]; int dH=rref(Gt,h,4*k,piv);
  /* Gt first dH rows: basis of Hbar */
  u128 good;
  if(k==1){ good=qp(dH)-1; }
  else {
    /* for a covector mu on F^k (or a 2 x k matrix for lines when k=3), dim of {g in Hbar: mu g=0} */
    #define SUBDIM(MU,mr) ({ int Bm[144]; int c=0; for(int l=0;l<dH;l++){ for(int rr=0;rr<(mr);rr++) for(int a=0;a<4;a++){ long s=0; for(int r=0;r<k;r++) s+=(long)(MU)[rr*k+r]*Gt[l*4*k+r*4+a]; Bm[l*(4*(mr))+rr*4+a]=md(s);} c++; } int Kb[144]; /* rank of map */ int Bt[144]; int m2=4*(mr); /* transpose: rank of dH x m2 */ memcpy(Bt,Bm,sizeof(int)*dH*m2); int rk=rref(Bt,dH,m2,NULL); dH-rk; })
    if(k==2){
      u128 s=0;
      for(int t=0;t<=P;t++){ int mu[2]; if(t<P){mu[0]=1;mu[1]=t;} else {mu[0]=0;mu[1]=1;} int d=SUBDIM(mu,1); s+=qp(d)-1; }
      good=qp(dH)-1-s;
    } else { /* k==3 */
      u128 sumP=0, R1=0;
      /* planes <-> covectors mu in P^2 */
      for(int a=0;a<P;a++) for(int b=0;b<P;b++){ int mu[3]={1,a,b}; sumP+=qp(SUBDIM(mu,1)); }
      for(int b=0;b<P;b++){ int mu[3]={0,1,b}; sumP+=qp(SUBDIM(mu,1)); }
      { int mu[3]={0,0,1}; sumP+=qp(SUBDIM(mu,1)); }
      /* lines ell = span(v), annihilator 2 x 3 */
      int vs[3];
      for(int a=0;a<P;a++) for(int b=0;b<P;b++){ vs[0]=1;vs[1]=a;vs[2]=b; int mu[6]={md(-a),1,0, md(-b),0,1}; R1+=qp(SUBDIM(mu,2))-1; }
      for(int b=0;b<P;b++){ int mu[6]={1,0,0, 0,md(-b),1}; R1+=qp(SUBDIM(mu,2))-1; } /* v=(0,1,b) */
      { int mu[6]={1,0,0, 0,1,0}; R1+=qp(SUBDIM(mu,2))-1; } /* v=(0,0,1) */
      (void)vs;
      u128 le2 = sumP - (u128)(P*P+P) - (u128)P*R1;
      good=qp(dH)-le2;
    }
  }
  return qp(h-dH)*good;
}
static void mul(const int *A,const int *B,int *C){ for(int i=0;i<n;i++) for(int j=0;j<n;j++){ long s=0; for(int t=0;t<n;t++) s+=(long)A[i*n+t]*B[t*n+j]; C[i*n+j]=md(s);} }
static int commute(const int *A,const int *B){ int C1[9],C2[9]; mul(A,B,C1); mul(B,A,C2); return memcmp(C1,C2,sizeof(int)*n*n)==0; }
static int nilp(const int *A){ int B[9],C[9]; memcpy(B,A,sizeof(int)*n*n); for(int e=1;e<n;e++){ mul(B,A,C); memcpy(B,C,sizeof(int)*n*n);} for(int i=0;i<n*n;i++) if(B[i]) return 0; return 1; }
/* enumerate span of basis (d x n*n) */
/* nilpotent elements of the span of basis B (d x n*n), stored in out (malloc'd) */
static int nilspan(const int *B,int d,int **outp){ long tot=1; for(int i=0;i<d;i++) tot*=P; int cnt=0,cap=1024; int c[16]; int *out=malloc(sizeof(int)*cap*9); int A[9];
  for(long idx=0;idx<tot;idx++){ long t=idx; for(int i=0;i<d;i++){c[i]=t%P;t/=P;} for(int e=0;e<n*n;e++){ long s=0; for(int i=0;i<d;i++) s+=(long)c[i]*B[i*n*n+e]; A[e]=md(s);}
    if(!nilp(A)) continue; if(cnt==cap){cap*=2; out=realloc(out,sizeof(int)*cap*9);} memcpy(out+cnt*n*n,A,sizeof(int)*n*n); cnt++; }
  *outp=out; return cnt; }
static int centbasis(const int *X,int *B){ /* basis of {A: XA=AX} */ int Em2[81*81]; int nv=n*n; int eq=0;
  for(int i=0;i<n;i++) for(int j=0;j<n;j++){ for(int t=0;t<nv;t++) Em2[eq*nv+t]=0; for(int t=0;t<n;t++){ Em2[eq*nv+t*n+j]=md(Em2[eq*nv+t*n+j]+X[i*n+t]); Em2[eq*nv+i*n+t]=md(Em2[eq*nv+i*n+t]-X[t*n+j]); } eq++; }
  return kernel(Em2,eq,nv,B); }
static void pr(u128 x){ char b[64]; int i=63; b[i]=0; if(x==0){printf("0");return;} while(x){ b[--i]='0'+(int)(x%10); x/=10;} printf("%s",b+i); }
int main(int argc,char**argv){
  P=atoi(argv[1]); n=atoi(argv[2]); /* Jordan type of Phi from argv[3..] */
  memset(PHI,0,sizeof PHI); int pos=0; for(int a=3;a<argc;a++){ int b=atoi(argv[a]); for(int t=0;t<b-1;t++) PHI[(pos+t)*4+pos+t+1]=1; pos+=b; }
  /* nilpotent reps of n x n: by partitions */
  int reps[3][9]; int nr=0; const char *names[3];
  memset(reps,0,sizeof reps);
  if(n==1){ nr=1; names[0]="0"; }
  if(n==2){ nr=2; names[0]="0"; names[1]="2"; reps[1][1]=1; }
  if(n==3){ nr=3; names[0]="0"; names[1]="21"; reps[1][1]=1; names[2]="3"; reps[2][1]=1; reps[2][5]=1; }
  int B[81*9]; int *nil;
  /* level 1: X rep != 0 : sum over Y,Z in nilpotent centralizer, commuting */
  for(int r=1;r<nr;r++){
    int d=centbasis(reps[r],B); int nl=nilspan(B,d,&nil);
    u128 s=0; for(int i=0;i<nl;i++) for(int j=0;j<nl;j++) if(commute(nil+i*n*n,nil+j*n*n)) s+=val(reps[r],nil+i*n*n,nil+j*n*n);
    printf("X %s Ysum ",names[r]); pr(s); printf("\n"); free(nil);
  }
  /* X = 0, Y rep != 0: Z in nilpotent centralizer of Y */
  int Z0[9]={0};
  for(int r=1;r<nr;r++){
    int d=centbasis(reps[r],B); int cnt=nilspan(B,d,&nil); u128 s=0;
    for(int i=0;i<cnt;i++) s+=val(Z0,reps[r],nil+i*n*n); free(nil);
    printf("X 0 Y %s Zsum ",names[r]); pr(s); printf("\n");
  }
  /* X = Y = 0, Z rep */
  for(int r=0;r<nr;r++){ printf("X 0 Y 0 Z %s val ",names[r]); pr(val(Z0,Z0,reps[r])); printf("\n"); }
  return 0;
}
