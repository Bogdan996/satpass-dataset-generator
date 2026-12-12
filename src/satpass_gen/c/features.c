/* Noisy 10 Hz local tracklets, derivatives, robust LOS fits, and row schema. */
#include "generator.h"

static double _wrap_2pi(double x)
{
    x = fmod(x, GEN_TAU);
    return x < 0.0 ? x + GEN_TAU : x;
}

static double _angle_delta(double next, double prev)
{
    double d = fmod(next - prev + M_PI, GEN_TAU);
    if (d < 0.0) d += GEN_TAU;
    return d - M_PI;
}

static int _finite3(const double x[3])
{
    return isfinite(x[0]) && isfinite(x[1]) && isfinite(x[2]);
}

static int _cmp_double(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static double _normal(RngState *rng)
{
    double u1 = fmax(rng_uniform(rng), 1e-15);
    double u2 = rng_uniform(rng);
    return sqrt(-2.0 * log(u1)) * cos(GEN_TAU * u2);
}

static void _local_los(double az, double el, double out[3])
{
    double ce = cos(el);
    out[0] = ce * sin(az); /* east */
    out[1] = ce * cos(az); /* north */
    out[2] = sin(el);      /* up */
}

static void _perturb_tangent(double az, double el, double da, double de,
                             double *az_out, double *el_out)
{
    double u[3], ea[3], ee[3], p[3];
    _local_los(az, el, u);
    ea[0] = cos(az); ea[1] = -sin(az); ea[2] = 0.0;
    ee[0] = -sin(el)*sin(az); ee[1] = -sin(el)*cos(az); ee[2] = cos(el);
    p[0] = u[0] + tan(da)*ea[0] + tan(de)*ee[0];
    p[1] = u[1] + tan(da)*ea[1] + tan(de)*ee[1];
    p[2] = u[2] + tan(da)*ea[2] + tan(de)*ee[2];
    double n = sqrt(p[0]*p[0] + p[1]*p[1] + p[2]*p[2]);
    p[0] /= n; p[1] /= n; p[2] /= n;
    *az_out = _wrap_2pi(atan2(p[0], p[1]));
    *el_out = asin(fmax(-1.0, fmin(1.0, p[2])));
}

static void _azel_to_eci_los(double az, double el, const StationCfg *s,
                             double gmst, double out[3])
{
    double enu[3], ecef[3];
    _local_los(az, el, enu);
    double slon=sin(s->lon_rad), clon=cos(s->lon_rad);
    double slat=sin(s->lat_rad), clat=cos(s->lat_rad);
    ecef[0] = -slon*enu[0] - slat*clon*enu[1] + clat*clon*enu[2];
    ecef[1] =  clon*enu[0] - slat*slon*enu[1] + clat*slon*enu[2];
    ecef[2] =                 clat*enu[1]      + slat*enu[2];
    ecef_to_eci_vec(ecef, gmst, out);
}

static int _solve3(double a[3][3], double b[3], double x[3])
{
    double m[3][4];
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) m[i][j]=a[i][j];
    for (int i=0;i<3;i++) m[i][3]=b[i];
    for (int k=0;k<3;k++) {
        int p=k;
        for (int i=k+1;i<3;i++) if (fabs(m[i][k])>fabs(m[p][k])) p=i;
        if (fabs(m[p][k]) < 1e-14) return 0;
        if (p!=k) for (int j=k;j<4;j++) { double q=m[k][j];m[k][j]=m[p][j];m[p][j]=q; }
        double q=m[k][k]; for (int j=k;j<4;j++) m[k][j]/=q;
        for (int i=0;i<3;i++) if (i!=k) {
            q=m[i][k]; for (int j=k;j<4;j++) m[i][j]-=q*m[k][j];
        }
    }
    for (int i=0;i<3;i++) x[i]=m[i][3];
    return 1;
}

static int _fit_scalar(const double *t, const double *y, const double *w,
                       int n, double center, double c[3])
{
    double a[3][3]={{0}}, b[3]={0};
    for (int i=0;i<n;i++) {
        double x=t[i]-center, q[3]={1.0,x,x*x};
        for (int j=0;j<3;j++) {
            b[j]+=w[i]*q[j]*y[i];
            for (int k=0;k<3;k++) a[j][k]+=w[i]*q[j]*q[k];
        }
    }
    return _solve3(a,b,c);
}

int generator_fit_quadratic(const double *time,const double *values,int n,
                            double center,double coefficients_out[3])
{
    if(n<3)return 0;
    double *w=(double*)malloc((size_t)n*sizeof(double));
    if(!w)return 0;
    for(int i=0;i<n;i++)w[i]=1.0;
    int ok=_fit_scalar(time,values,w,n,center,coefficients_out);
    free(w);return ok;
}

static int _nearest_time(const double *t, int n, double target)
{
    int lo=0, hi=n-1;
    while (lo<hi) { int m=(lo+hi)/2; if (t[m]<target) lo=m+1; else hi=m; }
    int best=lo;
    if (best>0 && fabs(t[best-1]-target)<fabs(t[best]-target)) best--;
    return fabs(t[best]-target) <= 1e-7 ? best : -1;
}

static int _robust_fit(const double *time, const double *az, const double *el,
                       const double los[][3], int n_raw, double center,
                       double half_window, double fit_los[3], double fit_dlos[3],
                       double *rms_out, double *rate_sigma_out,
                       double *daz, double *del, double *d2az, double *d2el)
{
    int *ids=(int*)malloc((size_t)GEN_MAX_RAW*sizeof(int)), n=0;
    if(!ids)return 0;
    for (int i=0;i<n_raw;i++) if (n<GEN_MAX_RAW &&
                                   time[i] >= center-half_window-1e-9 &&
                                   time[i] <= center+half_window+1e-9) ids[n++]=i;
    if (n<3) { free(ids); return 0; }
    double *tt=(double*)malloc((size_t)n*sizeof(double));
    double *yy=(double*)malloc((size_t)n*sizeof(double));
    double *w=(double*)malloc((size_t)n*sizeof(double));
    double *res=(double*)malloc((size_t)n*sizeof(double));
    if (!tt || !yy || !w || !res) { free(ids);free(tt);free(yy);free(w);free(res);return 0; }
    for (int i=0;i<n;i++) {tt[i]=time[ids[i]];w[i]=1.0;}

    double cxyz[3][3]={{0}};
    for (int iter=0;iter<3;iter++) {
        for (int d=0;d<3;d++) {
            for (int i=0;i<n;i++) yy[i]=los[ids[i]][d];
            if (!_fit_scalar(tt,yy,w,n,center,cxyz[d])) {free(ids);free(tt);free(yy);free(w);free(res);return 0;}
        }
        double sum2=0.0;
        for (int i=0;i<n;i++) {
            double x=tt[i]-center, rr=0.0;
            for (int d=0;d<3;d++) {double e=los[ids[i]][d]-(cxyz[d][0]+cxyz[d][1]*x+cxyz[d][2]*x*x);rr+=e*e;}
            res[i]=sqrt(rr); sum2+=rr;
        }
        double scale=fmax(sqrt(sum2/n),1e-10), huber=1.345*scale;
        for (int i=0;i<n;i++) w[i]=res[i]<=huber?1.0:huber/res[i];
    }
    double norm=sqrt(cxyz[0][0]*cxyz[0][0]+cxyz[1][0]*cxyz[1][0]+cxyz[2][0]*cxyz[2][0]);
    if (!(norm>1e-12)) {free(ids);free(tt);free(yy);free(w);free(res);return 0;}
    for (int d=0;d<3;d++) fit_los[d]=cxyz[d][0]/norm;
    double dot=fit_los[0]*cxyz[0][1]+fit_los[1]*cxyz[1][1]+fit_los[2]*cxyz[2][1];
    for (int d=0;d<3;d++) fit_dlos[d]=(cxyz[d][1]-dot*fit_los[d])/norm;
    double sum2=0.0,sxx=0.0;
    for(int i=0;i<n;i++){sum2+=res[i]*res[i];double x=tt[i]-center;sxx+=w[i]*x*x;}
    *rms_out=sqrt(sum2/n); *rate_sigma_out=*rms_out/sqrt(fmax(sxx,1e-12));

    int anchor=_nearest_time(time,n_raw,center);
    if(anchor<0){free(ids);free(tt);free(yy);free(w);free(res);return 0;}
    for(int i=0;i<n;i++) yy[i]=az[anchor]+_angle_delta(az[ids[i]],az[anchor]);
    double caz[3],cel[3];
    if(!_fit_scalar(tt,yy,w,n,center,caz)){free(ids);free(tt);free(yy);free(w);free(res);return 0;}
    for(int i=0;i<n;i++) yy[i]=el[ids[i]];
    if(!_fit_scalar(tt,yy,w,n,center,cel)){free(ids);free(tt);free(yy);free(w);free(res);return 0;}
    *daz=caz[1];*d2az=2.0*caz[2];*del=cel[1];*d2el=2.0*cel[2];
    free(ids);free(tt);free(yy);free(w);free(res);return 1;
}

static int _finite_differences(const double *time,const double *az,const double *el,
                               int n,double t,double h,double *da,double *de,
                               double *d2a,double *d2e)
{
    int i0=_nearest_time(time,n,t), im=_nearest_time(time,n,t-h), ip=_nearest_time(time,n,t+h);
    int imm=_nearest_time(time,n,t-2*h), ipp=_nearest_time(time,n,t+2*h);
    if(i0<0)return 0;
    if(im>=0&&ip>=0){*da=_angle_delta(az[ip],az[im])/(2*h);*de=(el[ip]-el[im])/(2*h);
        *d2a=(_angle_delta(az[ip],az[i0])-_angle_delta(az[i0],az[im]))/(h*h);*d2e=(el[ip]-2*el[i0]+el[im])/(h*h);return 1;}
    if(ip>=0&&ipp>=0){*da=_angle_delta(az[ip],az[i0])/h;*de=(el[ip]-el[i0])/h;
        *d2a=(_angle_delta(az[ipp],az[ip])-_angle_delta(az[ip],az[i0]))/(h*h);*d2e=(el[ipp]-2*el[ip]+el[i0])/(h*h);return 1;}
    if(im>=0&&imm>=0){*da=_angle_delta(az[i0],az[im])/h;*de=(el[i0]-el[im])/h;
        *d2a=(_angle_delta(az[i0],az[im])-_angle_delta(az[im],az[imm]))/(h*h);*d2e=(el[i0]-2*el[im]+el[imm])/(h*h);return 1;}
    return 0;
}

int extract_pass_features(
    const double obs_times_s[GEN_N_OBS], const double obs_states[GEN_N_OBS][3],
    const double station_ecef[3], double gmst_epoch_rad,
    const double r0_current[3], const double v0_current[3],
    const double forward_states[GEN_N_FORWARD][2][3], const StationCfg *station,
    const GeneratorCfg *cfg, uint64_t noise_seed,
    double output[GEN_N_OBS][GEN_N_COLS])
{
    (void)station_ecef;
    double duration=obs_times_s[GEN_N_OBS-1], h=cfg->raw_cadence_s;
    if (cfg->derivative_method==GEN_DERIVATIVE_ANCHOR_GRID) {
        double az[GEN_N_OBS],el[GEN_N_OBS],los[GEN_N_OBS][3],sta[GEN_N_OBS][3];
        double da[GEN_N_OBS],de[GEN_N_OBS],d2a[GEN_N_OBS],d2e[GEN_N_OBS];
        double grid_h=obs_times_s[1]-obs_times_s[0], deg=M_PI/180.0;
        if (!(grid_h>0.0) || cfg->noise_enabled) return GEN_STATUS_NUMERIC_FAILURE;
        for(int i=0;i<GEN_N_OBS;i++){
            double gmst=_wrap_2pi(gmst_epoch_rad+GEN_EARTH_ROT_RATE*obs_times_s[i]),sv[3];
            station_state_eci(gmst,station->lat_rad,station->lon_rad,station->alt_km,sta[i],sv);
            compute_az_el_rad(obs_states[i],sta[i],gmst,station->lat_rad,station->lon_rad,&az[i],&el[i]);
            for(int d=0;d<3;d++)los[i][d]=obs_states[i][d]-sta[i][d];
            double n=sqrt(los[i][0]*los[i][0]+los[i][1]*los[i][1]+los[i][2]*los[i][2]);
            if(!isfinite(az[i])||!isfinite(el[i])||!(n>0.0))return GEN_STATUS_NUMERIC_FAILURE;
            for(int d=0;d<3;d++)los[i][d]/=n;
        }
        for(int i=0;i<GEN_N_OBS;i++)if(!_finite_differences(
            obs_times_s,az,el,GEN_N_OBS,obs_times_s[i],grid_h,&da[i],&de[i],&d2a[i],&d2e[i]))
            return GEN_STATUS_NUMERIC_FAILURE;
        static const int starts[GEN_N_FORWARD]={40,46,52,58,64,70,76};
        for(int i=0;i<GEN_N_OBS;i++){
            double *row=output[i];memset(row,0,GEN_N_COLS*sizeof(double));
            double gmst=_wrap_2pi(gmst_epoch_rad+GEN_EARTH_ROT_RATE*obs_times_s[i]);
            row[2]=sin(gmst);row[3]=cos(gmst);row[4]=gmst/GEN_TAU*GEN_SID_DAY_S;
            row[5]=sin(az[i]);row[6]=cos(az[i]);row[7]=sin(el[i]);row[8]=cos(el[i]);
            row[9]=da[i];row[10]=de[i];row[11]=sin(da[i]);row[12]=cos(da[i]);row[13]=sin(de[i]);row[14]=cos(de[i]);
            row[15]=d2a[i];row[16]=d2e[i];row[17]=sin(d2a[i]);row[18]=cos(d2a[i]);row[19]=sin(d2e[i]);row[20]=cos(d2e[i]);
            row[21]=az[i]/deg;row[22]=el[i]/deg;row[23]=sin(az[i]);row[24]=cos(az[i]);row[25]=sin(el[i]);row[26]=cos(el[i]);
            row[27]=obs_times_s[i];row[28]=los[i][0];row[29]=los[i][1];row[30]=los[i][2];row[31]=sta[i][0];row[32]=sta[i][1];row[33]=sta[i][2];
            row[34]=r0_current[0];row[35]=r0_current[1];row[36]=r0_current[2];row[37]=v0_current[0];row[38]=v0_current[1];row[39]=v0_current[2];
            for(int q=0;q<GEN_N_FORWARD;q++)for(int d=0;d<3;d++){row[starts[q]+d]=forward_states[q][0][d];row[starts[q]+3+d]=forward_states[q][1][d];}
            for(int c=2;c<GEN_N_COLS;c++)if(!isfinite(row[c]))return GEN_STATUS_NUMERIC_FAILURE;
        }
        return GEN_STATUS_OK;
    }
    double half=fmax(0.5*cfg->fit_window_s,2.0*h);
    double raw_t[GEN_MAX_RAW]; int n_raw=0;
    for(int i=0;i<GEN_N_OBS;i++){
        int kmax=(int)floor(half/h+1e-9);
        for(int k=-kmax;k<=kmax;k++){
            double t=obs_times_s[i]+k*h;
            if(t>=-1e-9&&t<=duration+1e-9){if(n_raw>=GEN_MAX_RAW)return GEN_STATUS_RAW_BUFFER_OVERFLOW;raw_t[n_raw++]=fmax(0.0,fmin(duration,t));}
        }
    }
    qsort(raw_t,(size_t)n_raw,sizeof(double),_cmp_double);
    int nu=0;for(int i=0;i<n_raw;i++)if(nu==0||fabs(raw_t[i]-raw_t[nu-1])>1e-8)raw_t[nu++]=raw_t[i];n_raw=nu;

    double *raw_az=(double*)malloc((size_t)n_raw*sizeof(double));
    double *raw_el=(double*)malloc((size_t)n_raw*sizeof(double));
    double (*raw_los)[3]=(double(*)[3])malloc((size_t)n_raw*3*sizeof(double));
    if(!raw_az||!raw_el||!raw_los){free(raw_az);free(raw_el);free(raw_los);return GEN_STATUS_NUMERIC_FAILURE;}
    RngState rng;rng_seed(&rng,noise_seed);
    double deg=M_PI/180.0;
    double bias[2]={0},ou[2]={0};
    if(cfg->noise_enabled){bias[0]=cfg->bias_sigma_deg*deg*_normal(&rng);bias[1]=cfg->bias_sigma_deg*deg*_normal(&rng);
        ou[0]=cfg->ou_sigma_deg*deg*_normal(&rng);ou[1]=cfg->ou_sigma_deg*deg*_normal(&rng);}
    double r[3]={r0_current[0],r0_current[1],r0_current[2]},v[3]={v0_current[0],v0_current[1],v0_current[2]},prev=0.0;
    double mask=cfg->el_min_deg*deg;
    for(int i=0;i<n_raw;i++){
        double dt=raw_t[i]-prev;if(fabs(dt)>1e-12)propagate_j2(r,v,dt,r,v);
        prev=raw_t[i];
        if(!_finite3(r)||!_finite3(v)){free(raw_az);free(raw_el);free(raw_los);return GEN_STATUS_NUMERIC_FAILURE;}
        double gmst=_wrap_2pi(gmst_epoch_rad+GEN_EARTH_ROT_RATE*raw_t[i]);double sr[3],sv[3],az,el;
        station_state_eci(gmst,station->lat_rad,station->lon_rad,station->alt_km,sr,sv);
        compute_az_el_rad(r,sr,gmst,station->lat_rad,station->lon_rad,&az,&el);
        if(!isfinite(az)||!isfinite(el)){free(raw_az);free(raw_el);free(raw_los);return GEN_STATUS_NUMERIC_FAILURE;}
        if(el<mask-2e-5){free(raw_az);free(raw_el);free(raw_los);return GEN_STATUS_VISIBILITY_VIOLATION;}
        double da=0,de=0;
        if(cfg->noise_enabled){double a=exp(-dt/fmax(cfg->ou_tau_s,1e-9));double q=cfg->ou_sigma_deg*deg*sqrt(fmax(0.0,1-a*a));
            ou[0]=a*ou[0]+q*_normal(&rng);ou[1]=a*ou[1]+q*_normal(&rng);
            da=bias[0]+ou[0]+cfg->white_sigma_deg*deg*_normal(&rng);de=bias[1]+ou[1]+cfg->white_sigma_deg*deg*_normal(&rng);}
        _perturb_tangent(az,el,da,de,&raw_az[i],&raw_el[i]);
        _azel_to_eci_los(raw_az[i],raw_el[i],station,gmst,raw_los[i]);
    }

    double clean_az[GEN_N_OBS],clean_el[GEN_N_OBS],noisy_az[GEN_N_OBS],noisy_el[GEN_N_OBS];
    double fit_los[GEN_N_OBS][3],fit_dlos[GEN_N_OBS][3],fit_rms[GEN_N_OBS],fit_sig[GEN_N_OBS];
    double da[GEN_N_OBS],de[GEN_N_OBS],d2a[GEN_N_OBS],d2e[GEN_N_OBS];
    double obs_los[GEN_N_OBS][3],obs_sta[GEN_N_OBS][3];
    for(int i=0;i<GEN_N_OBS;i++){
        double t=obs_times_s[i],gmst=_wrap_2pi(gmst_epoch_rad+GEN_EARTH_ROT_RATE*t),sv[3];
        station_state_eci(gmst,station->lat_rad,station->lon_rad,station->alt_km,obs_sta[i],sv);
        compute_az_el_rad(obs_states[i],obs_sta[i],gmst,station->lat_rad,station->lon_rad,&clean_az[i],&clean_el[i]);
        for(int d=0;d<3;d++)obs_los[i][d]=obs_states[i][d]-obs_sta[i][d];
        double ln=sqrt(obs_los[i][0]*obs_los[i][0]+obs_los[i][1]*obs_los[i][1]+obs_los[i][2]*obs_los[i][2]);
        for(int d=0;d<3;d++)obs_los[i][d]/=ln;
        int ia=_nearest_time(raw_t,n_raw,t);if(ia<0){free(raw_az);free(raw_el);free(raw_los);return GEN_STATUS_FIT_FAILURE;}
        noisy_az[i]=raw_az[ia];noisy_el[i]=raw_el[ia];double fda,fde,fd2a,fd2e;
        if(!_robust_fit(raw_t,raw_az,raw_el,raw_los,n_raw,t,half,fit_los[i],fit_dlos[i],&fit_rms[i],&fit_sig[i],&fda,&fde,&fd2a,&fd2e)){
            free(raw_az);free(raw_el);free(raw_los);return GEN_STATUS_FIT_FAILURE;}
        if(cfg->derivative_method==GEN_DERIVATIVE_QUADRATIC_FIT){da[i]=fda;de[i]=fde;d2a[i]=fd2a;d2e[i]=fd2e;}
        else if(!_finite_differences(raw_t,raw_az,raw_el,n_raw,t,h,&da[i],&de[i],&d2a[i],&d2e[i])){
            free(raw_az);free(raw_el);free(raw_los);return GEN_STATUS_FIT_FAILURE;}
    }
    free(raw_az);free(raw_el);free(raw_los);

    static const int starts[GEN_N_FORWARD]={40,46,52,58,64,70,76};
    for(int i=0;i<GEN_N_OBS;i++){
        double *row=output[i];memset(row,0,GEN_N_COLS*sizeof(double));
        double gmst=_wrap_2pi(gmst_epoch_rad+GEN_EARTH_ROT_RATE*obs_times_s[i]);
        row[2]=sin(gmst);row[3]=cos(gmst);row[4]=gmst/GEN_TAU*GEN_SID_DAY_S;
        row[5]=sin(noisy_az[i]);row[6]=cos(noisy_az[i]);row[7]=sin(noisy_el[i]);row[8]=cos(noisy_el[i]);
        row[9]=da[i];row[10]=de[i];row[11]=sin(da[i]);row[12]=cos(da[i]);row[13]=sin(de[i]);row[14]=cos(de[i]);
        row[15]=d2a[i];row[16]=d2e[i];row[17]=sin(d2a[i]);row[18]=cos(d2a[i]);row[19]=sin(d2e[i]);row[20]=cos(d2e[i]);
        row[21]=clean_az[i]/deg;row[22]=clean_el[i]/deg;row[23]=sin(clean_az[i]);row[24]=cos(clean_az[i]);row[25]=sin(clean_el[i]);row[26]=cos(clean_el[i]);
        row[27]=obs_times_s[i];row[28]=obs_los[i][0];row[29]=obs_los[i][1];row[30]=obs_los[i][2];row[31]=obs_sta[i][0];row[32]=obs_sta[i][1];row[33]=obs_sta[i][2];
        row[34]=r0_current[0];row[35]=r0_current[1];row[36]=r0_current[2];row[37]=v0_current[0];row[38]=v0_current[1];row[39]=v0_current[2];
        for(int q=0;q<GEN_N_FORWARD;q++)for(int d=0;d<3;d++){row[starts[q]+d]=forward_states[q][0][d];row[starts[q]+3+d]=forward_states[q][1][d];}
        row[82]=fit_los[i][0];row[83]=fit_los[i][1];row[84]=fit_los[i][2];row[85]=fit_dlos[i][0];row[86]=fit_dlos[i][1];row[87]=fit_dlos[i][2];row[88]=fit_rms[i];row[89]=fit_sig[i];
        for(int c=2;c<GEN_N_COLS;c++)if(!isfinite(row[c]))return GEN_STATUS_NUMERIC_FAILURE;
    }
    return GEN_STATUS_OK;
}
