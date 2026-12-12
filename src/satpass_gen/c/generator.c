/* Deterministic OpenMP batch orchestration. */
#include "generator.h"

#ifdef _OPENMP
#include <omp.h>
#endif

static const double FWD_DTS[GEN_N_FORWARD]={3600.0,7200.0,10800.0,60.0,120.0,180.0,600.0};

static uint64_t _mix64(uint64_t x)
{
    x += UINT64_C(0x9e3779b97f4a7c15);
    x = (x ^ (x >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)) * UINT64_C(0x94d049bb133111eb);
    return x ^ (x >> 31);
}

static int _finite_state(const double r[3],const double v[3])
{
    return isfinite(r[0])&&isfinite(r[1])&&isfinite(r[2])&&
           isfinite(v[0])&&isfinite(v[1])&&isfinite(v[2]);
}

int generator_abi_version(void){return GEN_ABI_VERSION;}
int generator_schema_version(void){return GEN_SCHEMA_VERSION;}
int generator_n_obs(void){return GEN_N_OBS;}

void generator_default_config(GeneratorCfg *cfg)
{
    memset(cfg,0,sizeof(*cfg));
    cfg->master_seed=42;
    cfg->station_lat_deg=55.7558;cfg->station_lon_deg=37.6173;cfg->station_alt_km=0.156;
    cfg->el_min_deg=5.0;cfg->max_scan_s=86400.0;cfg->scan_step_s=60.0;cfg->max_arc_s=3600.0;
    cfg->raw_cadence_s=0.1;cfg->fit_window_s=5.0;
    cfg->bias_sigma_deg=0.35;cfg->ou_sigma_deg=0.25;cfg->ou_tau_s=2.0;cfg->white_sigma_deg=0.25;
    cfg->derivative_method=GEN_DERIVATIVE_FINITE_DIFFERENCE;cfg->noise_enabled=1;
}

static void _process_one(const Sample6D *s,const StationCfg *station,
                         const GeneratorCfg *cfg,uint64_t sample_id,PassResult *pr)
{
    memset(pr,0,sizeof(*pr));pr->tle_index=(int64_t)sample_id;pr->sample=*s;
    double sr[3],sv[3],r0[3],v0[3];
    station_state_eci(s->gmst_rad,station->lat_rad,station->lon_rad,station->alt_km,sr,sv);
    build_state_topocentric(s->az_rad,s->el_rad,s->rho_km,s->rho_dot_km_s,
        s->omega_rad_s,s->psi_rad,sr,sv,s->gmst_rad,station,r0,v0);
    if(!_finite_state(r0,v0)){pr->status=GEN_STATUS_NUMERIC_FAILURE;return;}

    double start,end,gmst_start,rs[3],vs[3];int arc_type,status;
    if(!find_visible_arc(r0,v0,s->gmst_rad,station,cfg->el_min_deg*M_PI/180.0,
        cfg->max_scan_s,cfg->scan_step_s,cfg->max_arc_s,&start,&end,rs,vs,&gmst_start,
        &arc_type,&status)){pr->status=status;return;}
    pr->arc_start_s=start;pr->arc_end_s=end;pr->arc_type=arc_type;

    double duration=end-start,obs_t[GEN_N_OBS],obs_r[GEN_N_OBS][3];
    double r[3]={rs[0],rs[1],rs[2]},v[3]={vs[0],vs[1],vs[2]},prev=0.0;
    for(int i=0;i<GEN_N_OBS;i++){
        obs_t[i]=duration*(double)i/(GEN_N_OBS-1);double dt=obs_t[i]-prev;
        if(fabs(dt)>1e-12)propagate_j2(r,v,dt,r,v);
        prev=obs_t[i];
        if(!_finite_state(r,v)){pr->status=GEN_STATUS_NUMERIC_FAILURE;return;}
        obs_r[i][0]=r[0];obs_r[i][1]=r[1];obs_r[i][2]=r[2];
    }

    double fwd[GEN_N_FORWARD][2][3];
    for(int q=0;q<GEN_N_FORWARD;q++){
        propagate_j2(rs,vs,FWD_DTS[q],fwd[q][0],fwd[q][1]);
        if(!_finite_state(fwd[q][0],fwd[q][1])){pr->status=GEN_STATUS_NUMERIC_FAILURE;return;}
    }
    uint64_t noise_seed=_mix64(cfg->master_seed^UINT64_C(0xd1b54a32d192ed03)^_mix64(sample_id));
    status=extract_pass_features(obs_t,obs_r,station->ecef,gmst_start,rs,vs,fwd,station,cfg,noise_seed,pr->rows);
    if(status!=GEN_STATUS_OK){pr->status=status;return;}
    pr->status=GEN_STATUS_OK;pr->valid=1;
}

void generate_batch_v2(BatchResult *result,int n_samples,
                       const SamplerCfg *sampler_cfg,const GeneratorCfg *generator_cfg)
{
    result->n_total=n_samples;result->n_valid=0;
    result->results=(PassResult*)calloc((size_t)n_samples,sizeof(PassResult));
    if(!result->results)return;
    StationCfg station;generator_init_station(&station,generator_cfg->station_lat_deg,
        generator_cfg->station_lon_deg,generator_cfg->station_alt_km);
    int n_valid=0;
    #ifdef _OPENMP
    #pragma omp parallel for reduction(+:n_valid) schedule(dynamic,16)
    #endif
    for(int i=0;i<n_samples;i++){
        uint64_t sid=(uint64_t)(generator_cfg->start_sample_id+i);Sample6D sample;
        sampler_generate_indexed(&sample,sampler_cfg,generator_cfg->master_seed,sid);
        _process_one(&sample,&station,generator_cfg,sid,&result->results[i]);
        if(result->results[i].valid)n_valid++;
    }
    result->n_valid=n_valid;
}

void generate_batch(BatchResult *result,int n_samples,const SamplerCfg *cfg,
                    uint64_t seed,double el_min_deg,double max_scan_s,double scan_step_s)
{
    GeneratorCfg gc;generator_default_config(&gc);gc.master_seed=seed;gc.el_min_deg=el_min_deg;
    gc.max_scan_s=max_scan_s;gc.scan_step_s=scan_step_s;generate_batch_v2(result,n_samples,cfg,&gc);
}

void batch_free(BatchResult *result)
{
    free(result->results);result->results=NULL;result->n_total=0;result->n_valid=0;
}
