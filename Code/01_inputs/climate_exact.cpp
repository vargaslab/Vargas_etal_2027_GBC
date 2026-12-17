#include <Rcpp.h>
using namespace Rcpp;

// Native cells use the same joint complete-month mask for all three variables.
// [[Rcpp::export]]
NumericMatrix annual_area_aggregate(NumericMatrix tmin, NumericMatrix tmax,
                                   NumericMatrix ppt, NumericMatrix vpd,
                                   NumericVector row_area, int ncols) {
  int cells=tmin.nrow(), rows=cells/ncols;
  if (rows%12 || ncols%12 || tmin.ncol()!=12 || row_area.size()!=rows)
    stop("Native block must align with the target 0.5-degree grid");
  int coarse_cols=ncols/12, count=(rows/12)*coarse_cols;
  NumericMatrix out(count,5); // MAT, PPT, VPD, valid area, native count
  for(int q=0;q<cells;q++) {
    if(!R_finite(tmin(q,0)) || !R_finite(tmax(q,0)) ||
       !R_finite(ppt(q,0)) || !R_finite(vpd(q,0))) continue;
    double mat=0,pr=0,v=0; bool ok=true;
    for(int m=0;m<12;m++) {
      double a=tmin(q,m),b=tmax(q,m),c=ppt(q,m),d=vpd(q,m);
      if(!R_finite(a)||!R_finite(b)||!R_finite(c)||!R_finite(d)){ok=false;break;}
      mat+=(a+b)/24.;pr+=c;v+=d/12.;
    }
    if(!ok) continue;
    int r=q/ncols, col=q%ncols, id=(r/12)*coarse_cols+col/12;
    double w=row_area[r];
    out(id,0)+=w*mat;out(id,1)+=w*pr;out(id,2)+=w*v;
    out(id,3)+=w;out(id,4)+=1;
  }
  for(int i=0;i<count;i++) {
    if(out(i,3)>0) for(int v=0;v<3;v++) out(i,v)/=out(i,3);
    else for(int v=0;v<3;v++) out(i,v)=NA_REAL;
  }
  return out;
}

// Exact enumeration in focal-cell whitened space, one row per query.
// Factor columns are U00,U01,U02,U11,U12,U22 for upper chol(inverse).
// [[Rcpp::export]]
List exact_analog_scan(NumericMatrix historical, NumericMatrix modern,
                       NumericMatrix factors) {
  int n=historical.nrow(), nq=modern.nrow();
  if(historical.ncol()!=3 || modern.ncol()!=3 || factors.ncol()!=6 || factors.nrow()!=nq)
    stop("Invalid exact-scan dimensions");
  NumericVector best(nq);IntegerVector index(nq);
  for(int i=0;i<nq;i++) {
    if(i%50==0) checkUserInterrupt();
    double a=factors(i,0),b=factors(i,1),c=factors(i,2),
           d=factors(i,3),e=factors(i,4),f=factors(i,5);
    double x=modern(i,0),y=modern(i,1),z=modern(i,2);
    double minimum=R_PosInf;int selected=-1;
    for(int j=0;j<n;j++) {
      double dx=historical(j,0)-x,dy=historical(j,1)-y,dz=historical(j,2)-z;
      double u=a*dx+b*dy+c*dz,v=d*dy+e*dz,w=f*dz;
      double value=u*u+v*v+w*w;
      if(value<minimum){minimum=value;selected=j;}
    }
    best[i]=minimum;index[i]=selected+1;
  }
  return List::create(_["d2"]=best,_["index"]=index);
}
