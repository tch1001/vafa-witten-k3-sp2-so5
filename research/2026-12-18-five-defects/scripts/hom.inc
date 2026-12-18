/* exact test: do the supports of two finite-length modules (X_a,Y_a), (X_b,Y_b) meet?  iff Hom != 0, i.e. some nonzero M with X_a M = M X_b, Y_a M = M Y_b */
static int meet(const Mat*Xa,const Mat*Ya,const Mat*Xb,const Mat*Yb){
  int na=Xa->n, nb=Xb->n, nu=na*nb, nr=0; static ll A[64][32];
  for(int pass=0;pass<2;pass++){ const Mat*A1= pass?Ya:Xa; const Mat*B1= pass?Yb:Xb;
    for(int i=0;i<na;i++)for(int k=0;k<nb;k++){ for(int u=0;u<nu;u++)A[nr][u]=0;
      for(int j=0;j<na;j++)A[nr][j*nb+k]=(A[nr][j*nb+k]+A1->a[i][j])%P;
      for(int j=0;j<nb;j++)A[nr][i*nb+j]=md(A[nr][i*nb+j]-B1->a[j][k]);
      nr++; } }
  int rk=0; for(int c=0;c<nu&&rk<nr;c++){ int piv=-1; for(int i=rk;i<nr;i++)if(A[i][c]){piv=i;break;} if(piv<0)continue;
    for(int j=0;j<nu;j++){ll t=A[rk][j];A[rk][j]=A[piv][j];A[piv][j]=t;} ll iv=inv(A[rk][c]);
    for(int i=0;i<nr;i++)if(i!=rk&&A[i][c]){ll f=A[i][c]*iv%P; for(int j=0;j<nu;j++)A[i][j]=md(A[i][j]-f*A[rk][j]);} rk++; }
  return rk<nu;
}
