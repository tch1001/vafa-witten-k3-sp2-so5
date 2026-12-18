/* Fast weighted F_p point count for configuration localisation (CL), five defects.
   Mirrors cl.py of research/2026-12-18-four-defect-kinds, with 4-box local weights added.
   stdin: p nchunk r0 / ncol / (colour shape)*ncol / nlive / (slot idx)*nlive / ivx ivy ivl / lcoef*nlive / noniso pairs fixed {0,1},{2,3}
   out: sum_known npts nskip punct counts by signature */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long ll;
static ll P;
static ll md(ll a){a%=P; return a<0?a+P:a;}
static ll pw(ll a, ll e){ll r=1;a=md(a);while(e){if(e&1)r=r*a%P;a=a*a%P;e>>=1;}return r;}
static ll inv(ll a){return pw(a,P-2);}
enum {S1,S2,S11,S3,S111,S21,S4,S1111,S31,S22};
static int shsize[]={1,2,2,3,3,3,4,4,4,4};
static int ncoords[]={2,4,4,6,6,6,8,8,8,6};
#define MX 5
typedef struct { ll a[MX][MX]; int n; } Mat;
static void mmul(const Mat*A,const Mat*B,Mat*C){int n=A->n;C->n=n;for(int i=0;i<n;i++)for(int j=0;j<n;j++){ll s=0;for(int k=0;k<n;k++)s+=A->a[i][k]*B->a[k][j]%P;C->a[i][j]=s%P;}}
static void chart(int sh, ll*v, Mat*X, Mat*Y){
  int n=shsize[sh]; X->n=Y->n=n; memset(X->a,0,sizeof X->a); memset(Y->a,0,sizeof Y->a);
  if(sh==S1){X->a[0][0]=md(v[0]);Y->a[0][0]=md(v[1]);return;}
  if(sh==S2||sh==S11){ Mat C; C.n=2; memset(C.a,0,sizeof C.a); C.a[0][1]=md(-v[1]); C.a[1][0]=1; C.a[1][1]=md(-v[0]);
    Mat D; D.n=2; for(int i=0;i<2;i++)for(int j=0;j<2;j++) D.a[i][j]=md(v[2]*C.a[i][j]+(i==j?v[3]:0));
    if(sh==S2){*X=C;*Y=D;}else{*Y=C;*X=D;} return;}
  if(sh==S3||sh==S111){ Mat C; C.n=3; memset(C.a,0,sizeof C.a); C.a[0][2]=md(-v[2]); C.a[1][0]=1; C.a[1][2]=md(-v[1]); C.a[2][1]=1; C.a[2][2]=md(-v[0]);
    Mat C2; mmul(&C,&C,&C2); Mat D; D.n=3; for(int i=0;i<3;i++)for(int j=0;j<3;j++) D.a[i][j]=md(v[3]*C2.a[i][j]+v[4]*C.a[i][j]+(i==j?v[5]:0));
    if(sh==S3){*X=C;*Y=D;}else{*Y=C;*X=D;} return;}
  if(sh==S4||sh==S1111){ Mat C; C.n=4; memset(C.a,0,sizeof C.a); C.a[0][3]=md(-v[3]); C.a[1][0]=1; C.a[1][3]=md(-v[2]); C.a[2][1]=1; C.a[2][3]=md(-v[1]); C.a[3][2]=1; C.a[3][3]=md(-v[0]);
    Mat C2,C3; mmul(&C,&C,&C2); mmul(&C2,&C,&C3); Mat D; D.n=4; for(int i=0;i<4;i++)for(int j=0;j<4;j++) D.a[i][j]=md(v[4]*C3.a[i][j]+v[5]*C2.a[i][j]+v[6]*C.a[i][j]+(i==j?v[7]:0));
    if(sh==S4){*X=C;*Y=D;}else{*Y=C;*X=D;} return;}
  if(sh==S21){ ll c2=v[0],c3=v[1],d2=v[2],d3=v[3],e2=v[4],e3=v[5];
    ll c1=md(-c2*d3+c3*d2-c3*e3+d3*d3), d1=md(c3*e2-d2*d3), e1=md(-c2*e2+d2*d2-d2*e3+d3*e2);
    ll Xa[3][3]={{0,c1,d1},{1,c2,d2},{0,c3,d3}}, Ya[3][3]={{0,d1,e1},{0,d2,e2},{1,d3,e3}};
    for(int i=0;i<3;i++)for(int j=0;j<3;j++){X->a[i][j]=md(Xa[i][j]);Y->a[i][j]=md(Ya[i][j]);} return;}
  if(sh==S31){ /* basis 1,x,x^2,y; coords a1 a2 a3 b1 b2 b3 g2 g3 */
    ll a1=v[0],a2=v[1],a3=v[2],b1=v[3],b2=v[4],b3=v[5],g2=v[6],g3=v[7];
    ll a0=md(-a1*b3%P-a2*b3%P*b3%P+a3*b1%P+2*a3*b2%P*b3%P-a3*g3%P+b3*b3%P*b3%P);
    ll b0=md(-a3*b2%P*b2%P+a3*g2%P-b1*b3%P-b2*b3%P*b3%P);
    ll g1=md(a2*b2%P*b2%P-a2*g2%P+2*b1*b2%P+b2*b2%P*b3%P-b2*g3%P+b3*g2%P);
    ll g0=md(a1*b2%P*b2%P-a1*g2%P+a2*b2%P*b2%P*b3%P-a2*b3%P*g2%P-a3*b2%P*b2%P*b2%P+a3*b2%P*g2%P+b1*b1%P+2*b1*b2%P*b3%P-b1*g3%P-b2*b3%P*g3%P+b3*b3%P*g2%P);
    ll A[4]={a0,md(a1),md(a2),md(a3)}, B[4]={b0,md(b1),md(b2),md(b3)}, G[4]={g0,g1,md(g2),md(g3)};
    X->a[1][0]=1; X->a[2][1]=1; for(int i=0;i<4;i++){X->a[i][2]=A[i]; X->a[i][3]=B[i];}
    Y->a[3][0]=1; for(int i=0;i<4;i++){Y->a[i][1]=B[i]; Y->a[i][3]=G[i];}
    for(int i=0;i<4;i++){ ll s=0; for(int k=0;k<4;k++)s+=X->a[i][k]*B[k]%P; Y->a[i][2]=s%P; } return; }
  if(sh==S22){ /* basis 1,x,y,xy; coords al0 al1 al2 be0 be1 be2 (al3=be3=0: GL2-orbit directions) */
    ll al[4]={md(v[0]),md(v[1]),md(v[2]),0}, be[4]={md(v[3]),md(v[4]),md(v[5]),0};
    ll u[4]={al[2]*be[0]%P, al[2]*be[1]%P, (al[0]+al[2]*be[2])%P, al[1]};
    ll w[4]={al[0]*be[1]%P, (al[1]*be[1]+be[0])%P, al[2]*be[1]%P, be[2]};
    X->a[1][0]=1; X->a[3][2]=1; for(int i=0;i<4;i++){X->a[i][1]=al[i]; X->a[i][3]=u[i];}
    Y->a[2][0]=1; Y->a[3][1]=1; for(int i=0;i<4;i++){Y->a[i][2]=be[i]; Y->a[i][3]=w[i];} return; }
  fprintf(stderr,"bad shape\n"); exit(1);
}
/* polynomials: coeff arrays low->high, length deg+1, deg=-1 for zero */
typedef struct { ll c[24]; int d; } Pol;
static void ptrim(Pol*a){while(a->d>=0&&a->c[a->d]==0)a->d--;}
static void pmul(const Pol*a,const Pol*b,Pol*r){Pol t; if(a->d<0||b->d<0){r->d=-1;return;} t.d=a->d+b->d; for(int i=0;i<=t.d;i++)t.c[i]=0; for(int i=0;i<=a->d;i++)if(a->c[i])for(int j=0;j<=b->d;j++)t.c[i+j]=(t.c[i+j]+a->c[i]*b->c[j])%P; *r=t; ptrim(r);}
static void pdivmod(const Pol*a,const Pol*b,Pol*q,Pol*r){Pol R=*a,Q; Q.d=a->d-b->d; if(Q.d<0)Q.d=0; for(int i=0;i<=Q.d;i++)Q.c[i]=0; ll iv=inv(b->c[b->d]);
  while(R.d>=b->d && R.d>=0){ll c=R.c[R.d]*iv%P; int s=R.d-b->d; Q.c[s]=c; for(int i=0;i<=b->d;i++)R.c[i+s]=md(R.c[i+s]-c*b->c[i]); ptrim(&R);} ptrim(&Q); if(q)*q=Q; if(r)*r=R;}
static void pmonic(Pol*a){if(a->d<0)return; ll iv=inv(a->c[a->d]); for(int i=0;i<=a->d;i++)a->c[i]=a->c[i]*iv%P;}
static void pgcd(const Pol*a0,const Pol*b0,Pol*g){Pol a=*a0,b=*b0,r; ptrim(&a);ptrim(&b); while(b.d>=0){pdivmod(&a,&b,NULL,&r);a=b;b=r;} pmonic(&a); *g=a;}
static void pderiv(const Pol*a,Pol*r){Pol t; t.d=a->d-1; for(int i=1;i<=a->d;i++)t.c[i-1]=(ll)i%P*a->c[i]%P; if(t.d<0)t.d=-1; *r=t; ptrim(r);}
static void pdiv(const Pol*a,const Pol*b,Pol*q){pdivmod(a,b,q,NULL);}
static void charpoly(const Mat*M, Pol*r){ /* Faddeev-LeVerrier needs division by k<=4, fine for P>4 */
  int n=M->n; Mat Mk,A=*M,T; ll c[MX+1]; c[n]=1; Mk=*M;
  for(int k=1;k<=n;k++){ ll tr=0; for(int i=0;i<n;i++)tr+=Mk.a[i][i]; tr%=P; c[n-k]=md(-tr*inv(k));
    if(k<n){ for(int i=0;i<n;i++)Mk.a[i][i]=(Mk.a[i][i]+c[n-k])%P; mmul(&A,&Mk,&T); Mk=T; } }
  r->d=n; for(int i=0;i<=n;i++)r->c[i]=md(c[i]); }
/* square-free decomposition (Yun), char p > deg */
static int sqfree(const Pol*f, Pol S[], int mult[]){ int cnt=0; Pol fp,g,w,y,z; pderiv(f,&fp); pgcd(f,&fp,&g); pdiv(f,&g,&w); int m=1;
  while(w.d>0){ pgcd(&w,&g,&y); pdiv(&w,&y,&z); if(z.d>0){S[cnt]=z;mult[cnt]=m;cnt++;} pdiv(&g,&y,&g); w=y; m++; } return cnt; }
static int ncol; static int colidx[4], shp[4];
static int ISO(int a,int b){ return !((a<=1&&b<=1)||(a>=2&&b>=2)); }
/* rank mod P */
static int rankm(ll M[][MX], int r, int c){ ll A[2*MX][MX]; for(int i=0;i<r;i++)for(int j=0;j<c;j++)A[i][j]=md(M[i][j]); int rk=0;
  for(int col=0;col<c&&rk<r;col++){int piv=-1;for(int i=rk;i<r;i++)if(A[i][col]){piv=i;break;} if(piv<0)continue; for(int j=0;j<c;j++){ll t=A[rk][j];A[rk][j]=A[piv][j];A[piv][j]=t;}
    ll iv=inv(A[rk][col]); for(int i=0;i<r;i++)if(i!=rk&&A[i][col]){ll f=A[i][col]*iv%P; for(int j=0;j<c;j++)A[i][j]=md(A[i][j]-f*A[rk][j]);} rk++;} return rk; }
/* local fatness test: colour with matrices X,Y (n), cluster eigenvalue r of L=X+lam Y, cluster length 3: returns 1 if m^2==0 (fat), 0 if curvilinear */
static int is_fat3(const Mat*X,const Mat*Y,ll lam,ll r){
  int n=X->n; Mat L; L.n=n; for(int i=0;i<n;i++)for(int j=0;j<n;j++)L.a[i][j]=md((lam==P?Y->a[i][j]:X->a[i][j]+lam*Y->a[i][j])-(i==j?r:0));
  /* V = ker L^n */
  Mat Ln=L,T; for(int k=1;k<n;k++){mmul(&Ln,&L,&T);Ln=T;}
  /* kernel basis by elimination */
  ll A[MX][MX]; for(int i=0;i<n;i++)for(int j=0;j<n;j++)A[i][j]=Ln.a[i][j]; int pivc[MX],rk=0; int isp[MX]={0};
  for(int col=0;col<n&&rk<n;col++){int piv=-1;for(int i=rk;i<n;i++)if(A[i][col]){piv=i;break;} if(piv<0)continue; for(int j=0;j<n;j++){ll t=A[rk][j];A[rk][j]=A[piv][j];A[piv][j]=t;} ll iv=inv(A[rk][col]); for(int j=0;j<n;j++)A[rk][j]=A[rk][j]*iv%P;
    for(int i=0;i<n;i++)if(i!=rk&&A[i][col]){ll f=A[i][col];for(int j=0;j<n;j++)A[i][j]=md(A[i][j]-f*A[rk][j]);} pivc[rk]=col; isp[col]=1; rk++;}
  int dim=n-rk; if(dim!=3){fprintf(stderr,"fat3: dim %d\n",dim);exit(2);}
  ll B[MX][3]; int k=0; for(int f=0;f<n;f++)if(!isp[f]){ for(int i=0;i<n;i++)B[i][k]=0; B[f][k]=1; for(int i=0;i<rk;i++)B[pivc[i]][k]=md(-A[i][f]); k++; }
  /* x0 = eigenvalue of X on V: compute X v for eigen... use trace via: find coefficients: since V invariant, solve X B = B Xv */
  /* compute images and test m^2: need x0,y0. Get them from L restricted: x0 + lam y0 = r; and the y0: eigenvalue of Y on V. */
  /* find a common eigenvector: kernel of L on V intersected... simpler: trace of X|V = sum over basis coefficient; solve B Xv = X B via least squares on pivot rows of B */
  /* B has identity on free rows f: coefficient extraction: for vector u in V, its coords are u[f] at free positions */
  int fr[3]; k=0; for(int f=0;f<n;f++)if(!isp[f])fr[k++]=f;
  ll XV[3][3],YV[3][3];
  for(int j=0;j<3;j++){ for(int i=0;i<3;i++){ ll sx=0,sy=0; for(int t=0;t<n;t++){sx+=X->a[fr[i]][t]*B[t][j]%P; sy+=Y->a[fr[i]][t]*B[t][j]%P;} XV[i][j]=sx%P; YV[i][j]=sy%P; } }
  ll x0=(XV[0][0]+XV[1][1]+XV[2][2])%P*inv(3)%P, y0=(YV[0][0]+YV[1][1]+YV[2][2])%P*inv(3)%P;
  ll NX[3][3],NY[3][3]; for(int i=0;i<3;i++)for(int j=0;j<3;j++){NX[i][j]=md(XV[i][j]-(i==j?x0:0));NY[i][j]=md(YV[i][j]-(i==j?y0:0));}
  /* products */
  for(int a=0;a<3;a++){ ll (*A1)[3]= a==0?NX:(a==1?NX:NY); ll (*B1)[3]= a==0?NX:(a==1?NY:NY);
    for(int i=0;i<3;i++)for(int j=0;j<3;j++){ll s=0;for(int t=0;t<3;t++)s+=A1[i][t]*B1[t][j]%P; if(s%P) return 0;} }
  return 1;
}
static ll weight4(int cnt[4], Mat*X, Mat*Y, ll lam, ll r){
  int cols[4],nc=0,t=0; for(int c=0;c<4;c++)if(cnt[c]){cols[nc++]=c;t+=cnt[c];}
  if(nc==1) return 1;
  if(t<=3){ if(nc==2) return ISO(cols[0],cols[1])?2:1; return 3; }
  /* t==4 */
  if(nc==2){ if(!ISO(cols[0],cols[1])) return 1; int a=cols[0],b=cols[1]; if(cnt[a]==2) return 2;
    int b3 = cnt[a]==3? a : b; /* colour with 3 boxes */ int slot=-1; for(int s=0;s<ncol;s++)if(colidx[s]==b3)slot=s;
    return is_fat3(&X[slot],&Y[slot],lam,r)?3:2; }
  if(nc==3){ int dbl=-1; for(int i=0;i<3;i++)if(cnt[cols[i]]==2)dbl=cols[i]; int isoc=0; for(int i=0;i<3;i++)if(cols[i]!=dbl&&ISO(cols[i],dbl))isoc++; return isoc==2?4:3; }
  return 7;
}
#include "hom.inc"
static ll NPUNCT; static ll NCOLL; static ll PUNCT_SIG[64];
/* returns weight; sets *punct=1 if punctual (all boxes in one cluster) */

static int TD_=0; static int EUF_=0;
static void tdump(Mat*X,Mat*Y,ll w,int punct){
  /* projection with the most distinct roots among lambda=1..8 */
  int bestn=-1; ll bl=1;
  for(ll lam=1;lam<=(EUF_?P:8);lam++){ Pol tot; tot.d=0; tot.c[0]=1;
    for(int s=0;s<ncol;s++){ Mat L; L.n=X[s].n; for(int i=0;i<L.n;i++)for(int j=0;j<L.n;j++)L.a[i][j]=md(X[s].a[i][j]+lam*Y[s].a[i][j]); Pol c; charpoly(&L,&c); pmul(&tot,&c,&tot);}
    Pol d,g; pderiv(&tot,&d); pgcd(&tot,&d,&g); int nd=tot.d-g.d; if(nd>bestn){bestn=nd;bl=lam;} }
  char buf[1024]; int pos=0;
  for(int s=0;s<ncol;s++){ Mat L; L.n=X[s].n; for(int i=0;i<L.n;i++)for(int j=0;j<L.n;j++)L.a[i][j]=md(X[s].a[i][j]+bl*Y[s].a[i][j]);
    Pol c; charpoly(&L,&c); pos+=sprintf(buf+pos,"%s",s?",":"");
    for(ll x=0;x<P;x++){ while(c.d>0){ ll v=0; for(int k=c.d;k>=0;k--) v=(v*x+c.c[k])%P; if(v)break;
        Pol q,r,lin; lin.d=1; lin.c[0]=md(-x); lin.c[1]=1; pdivmod(&c,&lin,&q,&r); c=q; pos+=sprintf(buf+pos,"r%lld.",x);} }
    if(c.d>0){ pmonic(&c); pos+=sprintf(buf+pos,"q"); for(int k=0;k<=c.d;k++)pos+=sprintf(buf+pos,"%lld_",c.c[k]); pos+=sprintf(buf+pos,"."); } }
  fprintf(stderr,"T %s %lld %d\n",buf,w,punct);
}
static ll eu(Mat*X,Mat*Y,int K,int*punct){
  *punct=0; Pol Pc[4],tot; int best=-1; ll bestlam=0; Pol bestP[4];
  int nl=0; ll lams[64]; if(P>=11){for(int i=1;i<=8;i++)lams[nl++]=i;} else {for(ll l=0;l<P;l++)lams[nl++]=l; lams[nl++]=P;}
  for(int pass=0;pass<2;pass++){
    for(int li=0;li<nl;li++){ ll lam=lams[li]; tot.d=0;tot.c[0]=1;
      for(int s=0;s<ncol;s++){Mat L; L.n=X[s].n; for(int i=0;i<L.n;i++)for(int j=0;j<L.n;j++)L.a[i][j]= lam==P? Y[s].a[i][j] : md(X[s].a[i][j]+lam*Y[s].a[i][j]); charpoly(&L,&Pc[s]); pmul(&tot,&Pc[s],&tot);}
      Pol d,g; pderiv(&tot,&d); pgcd(&tot,&d,&g); int nd=tot.d-g.d; if(nd>best){best=nd;bestlam=lam%P==0&&lam==P?P:lam%P;for(int s=0;s<ncol;s++)bestP[s]=Pc[s];} if(nd>=K-1)break; /* eu is only called at a real meeting of two colours, so at most K-1 support points */ }
    if(best==K||pass==1||(K<=5&&!EUF_))break; /* K<=5: eu is only called at collisions, <=4 support points, <=6 bad slopes among the 8 tried, so the max over 8 is exact */
    /* second pass: all lambda in F_p */
    nl=0; for(ll l=0;l<P&&nl<63;l++)lams[nl++]=l; lams[nl++]=P; /* P means infinity: L=Y */
  }
  /* note: lambda = infinity not tried; separation needs < p+1 bad lambdas */
  ll lam=bestlam; Pol S[4][6]; int mu[4][6], ns[4];
  for(int s=0;s<ncol;s++) ns[s]=sqfree(&bestP[s],S[s],mu[s]);
  ll w=1; int found=0; int idx[4];
  int tot_combos=1; for(int s=0;s<ncol;s++)tot_combos*=(ns[s]+1);
  for(int cb=1;cb<tot_combos;cb++){ int x=cb; for(int s=0;s<ncol;s++){idx[s]=x%(ns[s]+1);x/=(ns[s]+1);}
    Pol G; int have=0; for(int s=0;s<ncol;s++)if(idx[s]){ if(!have){G=S[s][idx[s]-1];have=1;} else pgcd(&G,&S[s][idx[s]-1],&G);} if(!have||G.d<=0)continue;
    for(int s=0;s<ncol;s++)if(!idx[s]){Pol h; pgcd(&G,&bestP[s],&h); if(h.d>0)pdiv(&G,&h,&G);} int n=G.d; if(n<=0)continue;
    int cnt[4]={0,0,0,0}; int sum=0; for(int s=0;s<ncol;s++)if(idx[s]){cnt[colidx[s]]=mu[s][idx[s]-1]; sum+=cnt[colidx[s]];}
    found+=n*sum;
    if(sum==K){ *punct=1; return 0; }
    ll ww;
    if(sum==4){ if(n!=1){fprintf(stderr,"4-cluster not rational\n");exit(3);} ll r=md(-G.c[0]); ww=weight4(cnt,X,Y,lam,r); }
    else ww=weight4(cnt,X,Y,lam,0);
    for(int i=0;i<n;i++)w*=ww;
  }
  if(found!=K){fprintf(stderr,"found %d K %d\n",found,K);exit(4);}
  return w;
}

static int nlive_, lslot_[64], lidx_[64], ivx_, ivy_, ivl_; static ll lc_[64], invl_;
/* fill vals given free values already in vals (except solved), solving l=1 then traces; returns matrices */
static void solve_and_build(ll*vals, Mat*X, Mat*Y){
  ll cv[4][8];
  ll s=0; for(int i=0;i<nlive_;i++)if(i!=ivl_)s+=lc_[i]*vals[i]%P; vals[ivl_]=md((1-s)%P*invl_);
  for(int pass=0;pass<2;pass++){ int vv= pass==0?ivx_:ivy_; ll t0=0,t1=0;
    for(int e=0;e<2;e++){ vals[vv]=e; for(int sl=0;sl<ncol;sl++)for(int k=0;k<ncoords[shp[sl]];k++)cv[sl][k]=0; for(int i=0;i<nlive_;i++)cv[lslot_[i]][lidx_[i]]=vals[i];
      ll tr=0; for(int sl=0;sl<ncol;sl++){chart(shp[sl],cv[sl],&X[sl],&Y[sl]); for(int i=0;i<X[sl].n;i++)tr+= pass==0?X[sl].a[i][i]:Y[sl].a[i][i];} tr%=P; if(e==0)t0=tr;else t1=tr; }
    ll a=md(t1-t0); if(!a){fprintf(stderr,"trace not solvable\n");exit(5);} vals[vv]=md(-t0*inv(a)); }
  for(int sl=0;sl<ncol;sl++)for(int k=0;k<ncoords[shp[sl]];k++)cv[sl][k]=0; for(int i=0;i<nlive_;i++)cv[lslot_[i]][lidx_[i]]=vals[i];
  for(int sl=0;sl<ncol;sl++)chart(shp[sl],cv[sl],&X[sl],&Y[sl]);
}
static ll evp(const Pol*f, ll z){ ll r=0; for(int i=f->d;i>=0;i--) r=(r*z+f->c[i])%P; return r; }

/* roots in F_p of a monic polynomial of degree 1..3 by table; returns -1 for other degrees (caller falls back) */
static unsigned char *RT2n,*RT3n; static unsigned char (*RT2)[2],(*RT3)[3];
static void build_tables(void){ RT2n=calloc(P*P,1); RT2=calloc(P*P,2); RT3n=calloc(P*P*P,1); RT3=calloc(P*P*P,3);
  for(ll r1=0;r1<P;r1++)for(ll r2=r1;r2<P;r2++){ ll c0=r1*r2%P, c1=md(-(r1+r2)); ll id=c0*P+c1; RT2[id][RT2n[id]++]=r1; if(r2!=r1)RT2[id][RT2n[id]++]=r2; }
  for(ll c0=0;c0<P;c0++)for(ll c1=0;c1<P;c1++)for(ll c2=0;c2<P;c2++){ ll id=(c0*P+c1)*P+c2; for(ll x=0;x<P;x++){ ll v=((x+c2)*x%P+c1)%P*x%P+c0; if(v%P==0)RT3[id][RT3n[id]++]=x; } }
}
static int roots(const Pol*f, ll*R){ Pol g=*f; ptrim(&g); if(g.d<1)return -1; pmonic(&g);
  if(g.d==1){R[0]=md(-g.c[0]);return 1;}
  if(g.d==2){ ll id=g.c[0]*P+g.c[1]; for(int k=0;k<RT2n[id];k++)R[k]=RT2[id][k]; return RT2n[id]; }
  if(g.d==3){ ll id=(g.c[0]*P+g.c[1])*P+g.c[2]; for(int k=0;k<RT3n[id];k++)R[k]=RT3[id][k]; return RT3n[id]; }
  { int n=0; for(ll x=0;x<P;x++){ ll v=0; for(int i=g.d;i>=0;i--)v=(v*x+g.c[i])%P; if(!v)R[n++]=x; } return n; }
}
int main(){ TD_=getenv("TDUMP")!=NULL; EUF_=getenv("EUFULL")!=NULL;
  int nchunk,r0; if(scanf("%lld %d %d",&P,&nchunk,&r0)!=3)return 1; if(scanf("%d",&ncol)!=1)return 1;
  for(int s=0;s<ncol;s++)if(scanf("%d %d",&colidx[s],&shp[s])!=2)return 1;
  if(scanf("%d",&nlive_)!=1)return 1; for(int i=0;i<nlive_;i++)if(scanf("%d %d",&lslot_[i],&lidx_[i])!=2)return 1;
  int inner; if(scanf("%d %d %d %d",&ivx_,&ivy_,&ivl_,&inner)!=4)return 1; for(int i=0;i<nlive_;i++){if(scanf("%lld",&lc_[i])!=1)return 1;lc_[i]=md(lc_[i]);}
  build_tables();
  int K=0; for(int s=0;s<ncol;s++)K+=shsize[shp[s]];
  if(lc_[ivl_]==0){fprintf(stderr,"l coefficient zero mod p\n");exit(6);} invl_=inv(lc_[ivl_]);
  /* singles: slots with shape S1; requirement: solved vars and inner in S1 slots */
  int isS1[4]; for(int s=0;s<ncol;s++)isS1[s]=shp[s]==S1;
  if(!isS1[lslot_[ivx_]]||!isS1[lslot_[ivy_]]||!isS1[lslot_[ivl_]]||!isS1[lslot_[inner]]){fprintf(stderr,"solved/inner vars must be in single-box colours\n");exit(7);}
  int fv[64],nf=0; for(int i=0;i<nlive_;i++)if(i!=ivx_&&i!=ivy_&&i!=ivl_&&i!=inner)fv[nf++]=i;
  ll vals[64],v0[64],v1[64]; ll total=0,npts=0,npunct=0,ncoll=0;
  ll tupl[64]; for(int i=0;i<nf;i++)tupl[i]=0; tupl[0]=r0;
  if(nf==0||r0>=P){fprintf(stderr,"bad\n");return 1;}
  while(1){
    Mat X[4],Y[4];
    for(int i=0;i<nlive_;i++)vals[i]=0; for(int i=0;i<nf;i++)vals[fv[i]]=tupl[i];
    vals[inner]=0;
    { /* fast solve: multi-box slots fixed; l and the traces are affine in single-box coordinates */
      ll cv[4][8]; for(int sl=0;sl<ncol;sl++)for(int k=0;k<ncoords[shp[sl]];k++)cv[sl][k]=0; for(int i=0;i<nlive_;i++)cv[lslot_[i]][lidx_[i]]=vals[i];
      ll trx=0,try_=0; for(int sl=0;sl<ncol;sl++)if(!isS1[sl]){chart(shp[sl],cv[sl],&X[sl],&Y[sl]); for(int i=0;i<X[sl].n;i++){trx+=X[sl].a[i][i];try_+=Y[sl].a[i][i];}}
      for(int e=0;e<2;e++){ ll*vv= e?v1:v0; memcpy(vv,vals,sizeof vals); vv[inner]=e;
        ll s=0; for(int i=0;i<nlive_;i++)if(i!=ivl_)s+=lc_[i]*vv[i]%P; vv[ivl_]=md((1-s)%P*invl_);
        vv[ivx_]=0; vv[ivy_]=0; ll sx=trx,sy=try_; for(int i=0;i<nlive_;i++)if(isS1[lslot_[i]]){ if(lidx_[i]==0)sx+=vv[i]; else sy+=vv[i]; }
        vv[ivx_]=md(-sx); vv[ivy_]=md(-sy); }
      if(getenv("CHECKSOLVE")){ ll w2[64]; memcpy(w2,v0,sizeof w2); Mat XX[4],YY[4]; solve_and_build(w2,XX,YY); for(int i=0;i<nlive_;i++)if(w2[i]!=v0[i]){fprintf(stderr,"fast solve mismatch\n");exit(9);} }
    }
    /* multi-box charpolys (independent of inner) */
    Pol cp[4],cq[4]; int multcoll=0;
    for(int sl=0;sl<ncol;sl++)if(!isS1[sl]){Mat L; L.n=X[sl].n; for(int i=0;i<L.n;i++)for(int j=0;j<L.n;j++)L.a[i][j]=md(X[sl].a[i][j]+Y[sl].a[i][j]); charpoly(&L,&cp[sl]); for(int i=0;i<L.n;i++)for(int j=0;j<L.n;j++)L.a[i][j]=md(X[sl].a[i][j]+2*Y[sl].a[i][j]); charpoly(&L,&cq[sl]);}
    for(int a=0;a<ncol;a++)for(int b=a+1;b<ncol;b++)if(!isS1[a]&&!isS1[b]&&ISO(colidx[a],colidx[b])){Pol g; pgcd(&cp[a],&cp[b],&g); if(g.d>0)multcoll=1;}
    /* single coords affine in t: x_s(t)= v0 + t (v1-v0) */
    int sx[4],sy[4]; for(int sl=0;sl<ncol;sl++)if(isS1[sl]){sx[sl]=sy[sl]=-1;}
    for(int i=0;i<nlive_;i++)if(isS1[lslot_[i]]){ if(lidx_[i]==0)sx[lslot_[i]]=i; else sy[lslot_[i]]=i; }
    /* candidate inner values t: where an S1 point can meet another colour's support */
    ll cand[256]; int nc=0, all=multcoll;
    ll dxs[4],dys[4],x0s[4],y0s[4];
    for(int sl=0;sl<ncol;sl++)if(isS1[sl]){ x0s[sl]= sx[sl]<0?0:v0[sx[sl]]; y0s[sl]= sy[sl]<0?0:v0[sy[sl]]; dxs[sl]= sx[sl]<0?0:md(v1[sx[sl]]-v0[sx[sl]]); dys[sl]= sy[sl]<0?0:md(v1[sy[sl]]-v0[sy[sl]]); }
    for(int a=0;a<ncol&&!all;a++)for(int b=0;b<ncol&&!all;b++){ if(a==b||!isS1[a]||!ISO(colidx[a],colidx[b]))continue;
      if(isS1[b]){ if(b<a)continue; /* x_a(t)=x_b(t), y_a(t)=y_b(t) */
        ll ex=md(x0s[a]-x0s[b]), fx=md(dxs[a]-dxs[b]), ey=md(y0s[a]-y0s[b]), fy=md(dys[a]-dys[b]);
        if(fx){ ll t=md(-ex*inv(fx)); if(md(ey+t*fy)==0)cand[nc++]=t; } else if(ex==0){ if(fy){cand[nc++]=md(-ey*inv(fy));} else if(ey==0) all=1; }
      } else { ll z0=md(x0s[a]+y0s[a]), dz=md(dxs[a]+dys[a]); ll R[8]; int nr=roots(&cp[b],R);
        if(nr<0){ all=1; break; }
        for(int k=0;k<nr;k++){ if(dz){ cand[nc++]=md((R[k]-z0)*inv(dz)); } else if(R[k]==z0) all=1; } }
      if(nc>240)all=1; }
    if(all){ nc=0; for(ll t=0;t<P;t++)cand[nc++]=t; }
    /* dedupe */
    { int m=0; for(int i=0;i<nc;i++){int dup=0; for(int j=0;j<m;j++)if(cand[j]==cand[i]){dup=1;break;} if(!dup)cand[m++]=cand[i];} nc=m; }
    npts+=P; total+=P-nc;
    for(int ci=0;ci<nc;ci++){ ll t=cand[ci];
      for(int i=0;i<nlive_;i++)vals[i]=md(v0[i]+t*(v1[i]-v0[i]));
      { ll cv[4][8]; for(int sl=0;sl<ncol;sl++)for(int k=0;k<ncoords[shp[sl]];k++)cv[sl][k]=0; for(int i=0;i<nlive_;i++)cv[lslot_[i]][lidx_[i]]=vals[i];
        for(int sl=0;sl<ncol;sl++)chart(shp[sl],cv[sl],&X[sl],&Y[sl]); }
      if(getenv("CHECKSOLVE")){ ll w2[64]; memcpy(w2,vals,sizeof w2); Mat XX[4],YY[4]; solve_and_build(w2,XX,YY); for(int i=0;i<nlive_;i++)if(w2[i]!=vals[i]){fprintf(stderr,"affine interpolation failed\n");exit(8);} }
      int real=0; for(int a=0;a<ncol&&!real;a++)for(int b=a+1;b<ncol&&!real;b++) if(ISO(colidx[a],colidx[b])&&meet(&X[a],&Y[a],&X[b],&Y[b]))real=1;
      if(!real){ total+=1; continue; }
      ncoll++;
      int punct=0; ll w=eu(X,Y,K,&punct); if(TD_) tdump(X,Y,w,punct); if(getenv("WDUMP")){fprintf(stderr,"W"); for(int i=0;i<nlive_;i++)fprintf(stderr," %lld",vals[i]); fprintf(stderr," : %lld %d\n",w,punct);}
      if(punct){npunct++; if(getenv("PDUMP")){fprintf(stderr,"PT"); for(int sl=0;sl<ncol;sl++){fprintf(stderr," %d",X[sl].n); for(int i=0;i<X[sl].n;i++)for(int j=0;j<X[sl].n;j++)fprintf(stderr," %lld",X[sl].a[i][j]); for(int i=0;i<X[sl].n;i++)for(int j=0;j<X[sl].n;j++)fprintf(stderr," %lld",Y[sl].a[i][j]);} fprintf(stderr,"\n");}}
      else total+=w;
    }
    int i=nf-1; while(i>=0){ if(i==0){tupl[0]+=nchunk; if(tupl[0]<P)break; i=-1; break;} tupl[i]++; if(tupl[i]<P)break; tupl[i]=0; i--; }
    if(i<0)break;
  }
  printf("%lld %lld %lld\n",total,npts,npunct); fprintf(stderr,"coll %lld\n",ncoll); return 0;
}
