/*------------------------------------------------------------------------------
* rtkpos.c : precise positioning
*
*          Copyright (C) 2007-2020 by T.TAKASU, All rights reserved.
*
* version : $Revision: 1.1 $ $Date: 2008/07/17 21:48:06 $
* history : 2007/01/12 1.0  new
*           2007/03/13 1.1  add slip detection by LLI flag
*           2007/04/18 1.2  add antenna pcv correction
*                           change rtkpos argin
*           2008/07/18 1.3  refactored
*           2009/01/02 1.4  modify rtk positioning api
*           2009/03/09 1.5  support glonass, gallileo and qzs
*           2009/08/27 1.6  fix bug on numerical exception
*           2009/09/03 1.7  add check of valid satellite number
*                           add check time sync for moving-base
*           2009/11/23 1.8  add api rtkopenstat(),rtkclosestat()
*                           add receiver h/w bias estimation
*                           add solution status output
*           2010/04/04 1.9  support ppp-kinematic and ppp-static modes
*                           support earth tide correction
*                           changed api:
*                               rtkpos()
*           2010/09/07 1.10 add elevation mask to hold ambiguity
*           2012/02/01 1.11 add extended receiver error model
*                           add glonass interchannel bias correction
*                           add slip detectior by L1-L5 gf jump
*                           output snr of rover receiver in residuals
*           2013/03/10 1.12 add otl and pole tides corrections
*           2014/05/26 1.13 support beidou and galileo
*                           add output of gal-gps and bds-gps time offset
*           2014/05/28 1.14 fix bug on memory exception with many sys and freq
*           2014/08/26 1.15 add functino to swap sol-stat file with keywords
*           2014/10/21 1.16 fix bug on beidou amb-res with pos2-bdsarmode=0
*           2014/11/08 1.17 fix bug on ar-degradation by unhealthy satellites
*           2015/03/23 1.18 residuals referenced to reference satellite
*           2015/05/20 1.19 no output solution status file with Q=0
*           2015/07/22 1.20 fix bug on base station position setting
*           2016/07/30 1.21 suppress single solution if !prcopt.outsingle
*                           fix bug on slip detection of backward filter
*           2016/08/20 1.22 fix bug on ddres() function
*           2018/10/10 1.13 support api change of satexclude()
*           2018/12/15 1.14 disable ambiguity resolution for gps-qzss
*           2019/08/19 1.15 fix bug on return value of resamb_LAMBDA()
*           2020/11/30 1.16 support of NavIC/IRNSS in API rtkpos()
*                           add detecting cycle slips by L1-Lx GF phase jump
*                           delete GLONASS IFB correction in ddres()
*                           use integer types in stdint.h
*           2026/12/18 1.17 fix review issues (IFLC bias init, BIE validation,
*                           IRN restamb/holdamb, ddidx/ddres bounds, leaks)
*                           add WL/NL AR for iono-free (IFLC) RTK with
*                           partial AR of NL (resamb_iflc(), parnl_iflc())
*                           add IFLC WL/NL AR threshold options
*                           (pos2-iflcwlminn,-iflcwlmaxfrac,-iflcwlmaxsig,
*                            -iflcwlminstd,-iflcnlminfix)
*           2026/12/20 1.18 partial AR min subset size by option pos2-parminamb
*                           instead of opt->minfix (hold count), no subset
*                           below the minimum
*                           BIE: fall through to ILS/partial AR if ratio-test
*                           fails, hold best integer candidate (fix-and-hold
*                           works with BIE on)
*                           IFLC AR: re-pair DD with reference of converged WL,
*                           restart MW average if frequency pair changes
*                           fix H layout (nx x n_c) in matmul of multistep
*                           (WL-NL/TCAR) constraint solvers
*           2026/12/20 1.19 IFLC AR: WL std with effective samples of correlated
*                           MW (pos2-iflcwltau), min MW arc (pos2-iflcwlmint),
*                           NL fix confirmation over epochs (pos2-iflcnlconfirm)
*                           IFLC measurement variance by exact LC noise factor
*                           per system/frequency pair
*                           IFLC NL bootstrapped success-rate test with inflated
*                           covariance (pos2-iflcnlqfact, pos2-iflcnlpsucc)
*           2026/12/22 1.20 fix IFLC AR gates: MW arc length in backward runs
*                           and with data gaps, order of NL success rate, NL
*                           confirmation with reference change/skipped epochs
*-----------------------------------------------------------------------------*/
#include <stdarg.h>
#include "rtklib.h"

/* erf() is not declared by math.h of glibc in strict C89 mode (-ansi) -------*/
extern double erf(double x);

/* constants/macros ----------------------------------------------------------*/

#define SQR(x)      ((x)*(x))
#define SQRT(x)     ((x)<=0.0||(x)!=(x)?0.0:sqrt(x))
#define MIN(x,y)    ((x)<=(y)?(x):(y))
#define ROUND(x)    (int)floor((x)+0.5)
#define MAXV(a,b)   ((a)>(b)?(a):(b))

#define VAR_POS     SQR(30.0) /* initial variance of receiver pos (m^2) */
#define VAR_VEL     SQR(10.0) /* initial variance of receiver vel ((m/s)^2) */
#define VAR_ACC     SQR(10.0) /* initial variance of receiver acc ((m/ss)^2) */
#define VAR_HWBIAS  SQR(1.0)  /* initial variance of h/w bias ((m/MHz)^2) */
#define VAR_GRA     SQR(0.001) /* initial variance of gradient (m^2) */
#define INIT_ZWD    0.15     /* initial zwd (m) */

#define PRN_HWBIAS  1E-6     /* process noise of h/w bias (m/MHz/sqrt(s)) */
#define GAP_RESION  120      /* gap to reset ionosphere parameters (epochs) */
#define MAXACC      30.0     /* max accel for doppler slip detection (m/s^2) */

#define VAR_HOLDAMB 0.001    /* constraint to hold ambiguity (cycle^2) */

#define TTOL_MOVEB  (1.0+2*DTTOL)
                             /* time sync tolerance for moving-baseline (s) */

/* number of parameters (pos,ionos,tropos,hw-bias,phase-bias,real,estimated) */
#define NF(opt)     ((opt)->ionoopt==IONOOPT_IFLC?1:(opt)->nf)
#define NP(opt)     ((opt)->dynamics==0?3:9)
#define NI(opt)     ((opt)->ionoopt!=IONOOPT_EST?0:MAXSAT)
#define NT(opt)     ((opt)->tropopt<TROPOPT_EST?0:((opt)->tropopt<TROPOPT_ESTG?2:6))
#define NL(opt)     ((opt)->glomodear!=2?0:NFREQGLO)
#define NB(opt)     ((opt)->mode<=PMODE_DGPS?0:MAXSAT*NF(opt))
#define NR(opt)     (NP(opt)+NI(opt)+NT(opt)+NL(opt))
#define NX(opt)     (NR(opt)+NB(opt))

/* state variable index */
#define II(s,opt)   (NP(opt)+(s)-1)                 /* ionos (s:satellite no) */
#define IT(r,opt)   (NP(opt)+NI(opt)+NT(opt)/2*(r)) /* tropos (r:0=rov,1:ref) */
#define IL(f,opt)   (NP(opt)+NI(opt)+NT(opt)+(f))   /* receiver h/w bias */
#define IB(s,f,opt) (NR(opt)+MAXSAT*(f)+(s)-1) /* phase bias (s:satno,f:freq) */

/* global variables ----------------------------------------------------------*/
static int statlevel=0;          /* rtk status output level (0:off) */
static FILE *fp_stat=NULL;       /* rtk status file pointer */
static char file_stat[1024]="";  /* rtk status file original path */
static gtime_t time_stat={0};    /* rtk status file time */
int partial_ar = DEF_PARTIAL_AR; /* partial ambiguity resolution flag */
int par_minamb = DEF_PAR_MINAMB; /* partial AR: min DD ambiguities of subset */
int bie_ar = DEF_BIE_AR;         /* best integer equivariant (BIE) estimator flag */

/* iono-free (IFLC) WL/NL AR thresholds (options pos2-iflc*) */
int    iflc_wlminn   =IFLC_WLMINN;   /* min MW samples per satellite to fix WL */
double iflc_wlmaxfrac=IFLC_WLMAXFRAC;/* max fraction of DD WL mean (cycle) */
double iflc_wlmaxsig =IFLC_WLMAXSIG; /* max std of DD WL mean (cycle) */
double iflc_wlminstd =IFLC_WLMINSTD; /* min std of single MW sample (cycle) */
int    iflc_nlminfix =IFLC_NLMINFIX; /* min DD ambiguities for NL search */
double iflc_wltau    =IFLC_WLTAU;    /* correlation time of MW samples (s) */
double iflc_wlmint   =IFLC_WLMINT;   /* min MW arc length to fix WL (s) */
int    iflc_nlconfirm=IFLC_NLCONFIRM;/* consecutive epochs to confirm NL fix */
double iflc_nlqfact  =IFLC_NLQFACT;  /* NL float std inflation for success rate */
double iflc_nlpsucc  =IFLC_NLPSUCC;  /* min bootstrapped NL success rate */

#define BIE_NCAND   20           /* max number of integer candidates used by BIE */

/* open solution status file ---------------------------------------------------
* open solution status file and set output level
* args   : char     *file   I   rtk status file
*          int      level   I   rtk status level (0: off)
* return : status (1:ok,0:error)
* notes  : file can constain time keywords (%Y,%y,%m...) defined in reppath().
*          The time to replace keywords is based on UTC of CPU time.
* output : solution status file record format
*
*   $POS,week,tow,stat,posx,posy,posz,posxf,posyf,poszf
*          week/tow : gps week no/time of week (s)
*          stat     : solution status
*          posx/posy/posz    : position x/y/z ecef (m) float
*          posxf/posyf/poszf : position x/y/z ecef (m) fixed
*
*   $VELACC,week,tow,stat,vele,veln,velu,acce,accn,accu,velef,velnf,veluf,accef,accnf,accuf
*          week/tow : gps week no/time of week (s)
*          stat     : solution status
*          vele/veln/velu    : velocity e/n/u (m/s) float
*          acce/accn/accu    : acceleration e/n/u (m/s^2) float
*          velef/velnf/veluf : velocity e/n/u (m/s) fixed
*          accef/accnf/accuf : acceleration e/n/u (m/s^2) fixed
*
*   $CLK,week,tow,stat,clk1,clk2,clk3,clk4
*          week/tow : gps week no/time of week (s)
*          stat     : solution status
*          clk1     : receiver clock bias GPS (ns)
*          clk2     : receiver clock bias GLO-GPS (ns)
*          clk3     : receiver clock bias GAL-GPS (ns)
*          clk4     : receiver clock bias BDS-GPS (ns)
*
*   $ION,week,tow,stat,sat,az,el,ion,ion-fixed
*          week/tow : gps week no/time of week (s)
*          stat     : solution status
*          sat      : satellite id
*          az/el    : azimuth/elevation angle(deg)
*          ion      : vertical ionospheric delay L1 (m) float
*          ion-fixed: vertical ionospheric delay L1 (m) fixed
*
*   $TROP,week,tow,stat,rcv,ztd,ztdf
*          week/tow : gps week no/time of week (s)
*          stat     : solution status
*          rcv      : receiver (1:rover,2:base station)
*          ztd      : zenith total delay (m) float
*          ztdf     : zenith total delay (m) fixed
*
*   $HWBIAS,week,tow,stat,frq,bias,biasf
*          week/tow : gps week no/time of week (s)
*          stat     : solution status
*          frq      : frequency (1:L1,2:L2,...)
*          bias     : h/w bias coefficient (m/MHz) float
*          biasf    : h/w bias coefficient (m/MHz) fixed
*
*   $SAT,week,tow,sat,frq,az,el,resp,resc,vsat,snr,fix,slip,lock,outc,slipc,rejc
*          week/tow : gps week no/time of week (s)
*          sat/frq  : satellite id/frequency (1:L1,2:L2,...)
*          az/el    : azimuth/elevation angle (deg)
*          resp     : pseudorange residual (m)
*          resc     : carrier-phase residual (m)
*          vsat     : valid data flag (0:invalid,1:valid)
*          snr      : signal strength (dbHz)
*          fix      : ambiguity flag  (0:no data,1:float,2:fixed,3:hold,4:ppp)
*          slip     : cycle-slip flag (bit1:slip,bit2:parity unknown)
*          lock     : carrier-lock count
*          outc     : data outage count
*          slipc    : cycle-slip count
*          rejc     : data reject (outlier) count
*
*-----------------------------------------------------------------------------*/
extern int rtkopenstat(const char *file, int level)
{
    gtime_t time=utc2gpst(timeget());
    char path[1024];
    
    trace(3,"rtkopenstat: file=%s level=%d\n",file,level);
    
    if (level<=0) return 0;
    
    reppath(file,path,time,"","");
    
    if (!(fp_stat=fopen(path,"w"))) {
        trace(1,"rtkopenstat: file open error path=%s\n",path);
        return 0;
    }
    strcpy(file_stat,file);
    time_stat=time;
    statlevel=level;
    return 1;
}
/* close solution status file --------------------------------------------------
* close solution status file
* args   : none
* return : none
*-----------------------------------------------------------------------------*/
extern void rtkclosestat(void)
{
    trace(3,"rtkclosestat:\n");
    
    if (fp_stat) fclose(fp_stat);
    fp_stat=NULL;
    file_stat[0]='\0';
    statlevel=0;
}
/* write solution status to buffer -------------------------------------------*/
extern int rtkoutstat(rtk_t *rtk, char *buff)
{
    ssat_t *ssat;
    double tow,pos[3],vel[3],acc[3],vela[3]={0},acca[3]={0},xa[3];
    int i,j,week,est,nfreq,nf=NF(&rtk->opt);
    char id[32],*p=buff;
    
    if (rtk->sol.stat<=SOLQ_NONE) {
        return 0;
    }
    /* write ppp solution status to buffer */
    if (rtk->opt.mode>=PMODE_PPP_KINEMA) {
        return pppoutstat(rtk,buff);
    }
    est=rtk->opt.mode>=PMODE_DGPS;
    nfreq=est?nf:1;
    tow=time2gpst(rtk->sol.time,&week);
    
    /* receiver position */
    if (est) {
        for (i=0;i<3;i++) xa[i]=i<rtk->na?rtk->xa[i]:0.0;
        p+=sprintf(p,"$POS,%d,%.3f,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n",week,tow,
                   rtk->sol.stat,rtk->x[0],rtk->x[1],rtk->x[2],xa[0],xa[1],
                   xa[2]);
    }
    else {
        p+=sprintf(p,"$POS,%d,%.3f,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n",week,tow,
                   rtk->sol.stat,rtk->sol.rr[0],rtk->sol.rr[1],rtk->sol.rr[2],
                   0.0,0.0,0.0);
    }
    /* receiver velocity and acceleration */
    if (est&&rtk->opt.dynamics) {
        ecef2pos(rtk->sol.rr,pos);
        ecef2enu(pos,rtk->x+3,vel);
        ecef2enu(pos,rtk->x+6,acc);
        if (rtk->na>=6) ecef2enu(pos,rtk->xa+3,vela);
        if (rtk->na>=9) ecef2enu(pos,rtk->xa+6,acca);
        p+=sprintf(p,"$VELACC,%d,%.3f,%d,%.4f,%.4f,%.4f,%.5f,%.5f,%.5f,%.4f,%.4f,%.4f,%.5f,%.5f,%.5f\n",
                   week,tow,rtk->sol.stat,vel[0],vel[1],vel[2],acc[0],acc[1],
                   acc[2],vela[0],vela[1],vela[2],acca[0],acca[1],acca[2]);
    }
    else {
        ecef2pos(rtk->sol.rr,pos);
        ecef2enu(pos,rtk->sol.rr+3,vel);
        p+=sprintf(p,"$VELACC,%d,%.3f,%d,%.4f,%.4f,%.4f,%.5f,%.5f,%.5f,%.4f,%.4f,%.4f,%.5f,%.5f,%.5f\n",
                   week,tow,rtk->sol.stat,vel[0],vel[1],vel[2],
                   0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0);
    }
    /* receiver clocks */
    p+=sprintf(p,"$CLK,%d,%.3f,%d,%d,%.3f,%.3f,%.3f,%.3f\n",
               week,tow,rtk->sol.stat,1,rtk->sol.dtr[0]*1E9,rtk->sol.dtr[1]*1E9,
               rtk->sol.dtr[2]*1E9,rtk->sol.dtr[3]*1E9);
    
    /* ionospheric parameters */
    if (est&&rtk->opt.ionoopt==IONOOPT_EST) {
        for (i=0;i<MAXSAT;i++) {
            ssat=rtk->ssat+i;
            if (!ssat->vs) continue;
            satno2id(i+1,id);
            j=II(i+1,&rtk->opt);
            xa[0]=j<rtk->na?rtk->xa[j]:0.0;
            p+=sprintf(p,"$ION,%d,%.3f,%d,%s,%.1f,%.1f,%.4f,%.4f\n",week,tow,
                       rtk->sol.stat,id,ssat->azel[0]*R2D,ssat->azel[1]*R2D,
                       rtk->x[j],xa[0]);
        }
    }
    /* tropospheric parameters */
    if (est&&(rtk->opt.tropopt==TROPOPT_EST||rtk->opt.tropopt==TROPOPT_ESTG)) {
        for (i=0;i<2;i++) {
            j=IT(i,&rtk->opt);
            xa[0]=j<rtk->na?rtk->xa[j]:0.0;
            p+=sprintf(p,"$TROP,%d,%.3f,%d,%d,%.4f,%.4f\n",week,tow,
                       rtk->sol.stat,i+1,rtk->x[j],xa[0]);
        }
    }
    /* receiver h/w bias */
    if (est&&rtk->opt.glomodear==2) {
        for (i=0;i<nfreq;i++) {
            j=IL(i,&rtk->opt);
            xa[0]=j<rtk->na?rtk->xa[j]:0.0;
            p+=sprintf(p,"$HWBIAS,%d,%.3f,%d,%d,%.4f,%.4f\n",week,tow,
                       rtk->sol.stat,i+1,rtk->x[j],xa[0]);
        }
    }
    return (int)(p-buff);
}
/* swap solution status file -------------------------------------------------*/
static void swapsolstat(void)
{
    gtime_t time=utc2gpst(timeget());
    char path[1024];
    
    if ((int)(time2gpst(time     ,NULL)/INT_SWAP_STAT)==
        (int)(time2gpst(time_stat,NULL)/INT_SWAP_STAT)) {
        return;
    }
    time_stat=time;
    
    if (!reppath(file_stat,path,time,"","")) {
        return;
    }
    if (fp_stat) fclose(fp_stat);
    
    if (!(fp_stat=fopen(path,"w"))) {
        trace(2,"swapsolstat: file open error path=%s\n",path);
        return;
    }
    trace(3,"swapsolstat: path=%s\n",path);
}
/* output solution status ----------------------------------------------------*/
static void outsolstat(rtk_t *rtk)
{
    ssat_t *ssat;
    double tow;
    char buff[MAXSOLMSG+1],id[32];
    int i,j,n,week,nfreq,nf=NF(&rtk->opt);
    
    if (statlevel<=0||!fp_stat||!rtk->sol.stat) return;
    
    trace(3,"outsolstat:\n");
    
    /* swap solution status file */
    swapsolstat();
    
    /* write solution status */
    n=rtkoutstat(rtk,buff); buff[n]='\0';
    
    fputs(buff,fp_stat);
    
    if (rtk->sol.stat==SOLQ_NONE||statlevel<=1) return;
    
    tow=time2gpst(rtk->sol.time,&week);
    nfreq=rtk->opt.mode>=PMODE_DGPS?nf:1;
    
    /* write residuals and status */
    for (i=0;i<MAXSAT;i++) {
        ssat=rtk->ssat+i;
        if (!ssat->vs) continue;
        satno2id(i+1,id);
        for (j=0;j<nfreq;j++) {
            fprintf(fp_stat,"$SAT,%d,%.3f,%s,%d,%.1f,%.1f,%.4f,%.4f,%d,%.1f,%d,%d,%d,%d,%d,%d\n",
                    week,tow,id,j+1,ssat->azel[0]*R2D,ssat->azel[1]*R2D,
                    ssat->resp[j],ssat->resc[j],ssat->vsat[j],
                    ssat->snr[j]*SNR_UNIT,ssat->fix[j],ssat->slip[j]&3,
                    ssat->lock[j],ssat->outc[j],ssat->slipc[j],ssat->rejc[j]);
        }
    }
}
/* save error message --------------------------------------------------------*/
static void errmsg(rtk_t *rtk, const char *format, ...)
{
    char buff[256],tstr[32];
    int n;
    va_list ap;
    time2str(rtk->sol.time,tstr,2);
    n=sprintf(buff,"%s: ",tstr+11);
    va_start(ap,format);
    n+=vsprintf(buff+n,format,ap);
    va_end(ap);
    n=n<MAXERRMSG-rtk->neb?n:MAXERRMSG-rtk->neb;
    memcpy(rtk->errbuf+rtk->neb,buff,n);
    rtk->neb+=n;
    trace(2,"%s",buff);
}
/* select observation index for an RTK frequency slot -------------------------
 * The plan is expressed by the RINEX band digit. This is necessary for BDS,
 * where B1I ('2') and B1C ('1') have the same code2idx() value but must occupy
 * separate RTK slots for nf=5 and nf=6. Search extended observations as well
 * as canonical frequency slots so both signals can be used. freqopt=1 selects
 * the alternate dual-frequency plan; BDS-2 is identified as PRN C01-C18.
 *-----------------------------------------------------------------------------*/
static int selfreqidx(const obsd_t *obs, int nf, int f, int freqopt)
{
    /* rows nf=1..6; characters are ordered RINEX band digits by RTK slot */
    static const char gps[6][7]={"1","12","125","125","125","125"};
    static const char glo[6][7]={"1","12","12","12","12","12"};
    static const char gal[6][7]={"1","17","175","1756","17568","17568"};
    static const char qzs[6][7]={"1","12","125","1256","1256","1256"};
    /* BDS: B1I=2, B3I=6, B2b=7, B2a=5, B1C=1, B2ab=8 */
    static const char bds[6][7]={"2","26","265","2657","26751","267518"};
    const char *plan=NULL;
    char band;
    int i,prn,row=(nf<1?0:nf>6?5:nf-1),sys=satsys(obs->sat,&prn);

    if (f<0||f>=nf||f>=6) return -1;
    if (nf==2&&freqopt==1) {
        switch (sys) {
            case SYS_GPS: plan="15"; break;
            case SYS_GLO: plan="1";  break;
            case SYS_GAL: plan="15"; break;
            case SYS_QZS: plan="15"; break;
            case SYS_CMP: plan=prn<=18?"2":"15"; break;
            default: return f<NFREQ+NEXOBS?f:-1;
        }
    }
    else {
        switch (sys) {
            case SYS_GPS: plan=gps[row]; break;
            case SYS_GLO: plan=glo[row]; break;
            case SYS_GAL: plan=gal[row]; break;
            case SYS_QZS: plan=qzs[row]; break;
            case SYS_CMP: plan=bds[row]; break;
            default: return f<NFREQ+NEXOBS?f:-1;
        }
    }
    if (!(band=plan[f])) return -1;

    for (i=0;i<NFREQ+NEXOBS;i++) {
        if (obs->code[i]!=CODE_NONE&&code2obs(obs->code[i])[0]==band) return i;
    }
    return -1;
}
/* single-differenced observable ---------------------------------------------*/
static double sdobs(const obsd_t *obs, int i, int j, int pi, int pj, int phase)
{
    double oi,oj;
    if (pi<0||pj<0) return 0.0;
    oi=phase?obs[i].L[pi]:obs[i].P[pi];
    oj=phase?obs[j].L[pj]:obs[j].P[pj];
    return oi==0.0||oj==0.0?0.0:oi-oj;
}
/* single-differenced geometry-free linear combination of phase --------------*/
static double gfobs(const obsd_t *obs, int i, int j, int nf, int k,
                    int freqopt, const nav_t *nav)
{
    double freq1,freq2,L1,L2;
    int p0=selfreqidx(obs+i,nf,0,freqopt),pk=selfreqidx(obs+i,nf,k,freqopt);
    int q0=selfreqidx(obs+j,nf,0,freqopt),qk=selfreqidx(obs+j,nf,k,freqopt);
    if (p0<0||pk<0||q0<0||qk<0) return 0.0;

    freq1=sat2freq(obs[i].sat,obs[i].code[p0],nav);
    freq2=sat2freq(obs[i].sat,obs[i].code[pk],nav);
    L1=sdobs(obs,i,j,p0,q0,1);
    L2=sdobs(obs,i,j,pk,qk,1);
    if (freq1==0.0||freq2==0.0||L1==0.0||L2==0.0) return 0.0;
    return L1*CLIGHT/freq1-L2*CLIGHT/freq2;
}
/* single-differenced measurement error variance -----------------------------*/
/* noise variance factor of iono-free LC: (f1^4+f2^4)/(f1^2-f2^2)^2 ---------
* frequency pairs follow the IFLC slot plan of selfreqidx() (slots 0 and 1) */
static double iffact(int sys, const prcopt_t *opt)
{
    double f1=FREQ1,f2=FREQ2;
    int alt=opt->nf==2&&opt->freqopt==1; /* alternate plan: L1/L5 */
    
    switch (sys) {
        case SYS_GLO: f1=FREQ1_GLO; f2=FREQ2_GLO; break;
        case SYS_GAL: f2=alt?FREQ5:FREQ7; break;
        case SYS_CMP: f1=alt?FREQ1:FREQ1_CMP; f2=alt?FREQ5:FREQ3_CMP; break;
        case SYS_IRN: f1=FREQ5; f2=FREQ9; break;
        case SYS_SBS: f2=FREQ5; break; /* L1/L5 in both plans */
        default:      f2=alt?FREQ5:FREQ2; break; /* GPS/QZS */
    }
    return (SQR(SQR(f1))+SQR(SQR(f2)))/SQR(SQR(f1)-SQR(f2));
}
static double varerr(int sat, int sys, double el, double bl, double dt, int f,
                     const prcopt_t *opt)
{
    double a,b,c=opt->err[3]*bl/1E4,d=CLIGHT*opt->sclkstab*dt,fact=1.0;
    double sinel=sin(el);
    int nf=NF(opt);
    
    if (f>=nf) fact=opt->eratio[f-nf];
    if (fact<=0.0) fact=opt->eratio[0];
    fact*=sys==SYS_GLO?EFACT_GLO:(sys==SYS_SBS?EFACT_SBS:EFACT_GPS);
    a=fact*opt->err[1];
    b=fact*opt->err[2];
    
    /* iono-free: amplification of measurement noise by the LC (the baseline
       length term c is not amplified) */
    if (opt->ionoopt==IONOOPT_IFLC) {
        double k=iffact(sys,opt);
        return 2.0*(k*(a*a+b*b/sinel/sinel)+c*c)+d*d;
    }
    return 2.0*(a*a+b*b/sinel/sinel+c*c)+d*d;
}
/* baseline length -----------------------------------------------------------*/
static double baseline(const double *ru, const double *rb, double *dr)
{
    int i;
    for (i=0;i<3;i++) dr[i]=ru[i]-rb[i];
    return norm(dr,3);
}
/* initialize state and covariance -------------------------------------------*/
static void initx(rtk_t *rtk, double xi, double var, int i)
{
    int j;
    rtk->x[i]=xi;
    for (j=0;j<rtk->nx;j++) {
        rtk->P[i+j*rtk->nx]=rtk->P[j+i*rtk->nx]=i==j?var:0.0;
    }
}
/* select common satellites between rover and reference station --------------*/
static int selsat(const obsd_t *obs, double *azel, int nu, int nr,
                  const prcopt_t *opt, int *sat, int *iu, int *ir)
{
    int i,j,k=0;
    
    trace(3,"selsat  : nu=%d nr=%d\n",nu,nr);
    
    for (i=0,j=nu;i<nu&&j<nu+nr;i++,j++) {
        if      (obs[i].sat<obs[j].sat) j--;
        else if (obs[i].sat>obs[j].sat) i--;
        else if (azel[1+j*2]>=opt->elmin) { /* elevation at base station */
            sat[k]=obs[i].sat; iu[k]=i; ir[k++]=j;
            trace(4,"(%2d) sat=%3d iu=%2d ir=%2d\n",k-1,obs[i].sat,i,j);
        }
    }
    return k;
}
/* temporal update of position/velocity/acceleration -------------------------*/
static void udpos(rtk_t *rtk, double tt)
{
    double *F,*P,*FP,*x,*xp,pos[3],Q[9]={0},Qv[9],var=0.0;
    int i,j,*ix,nx;
    
    trace(3,"udpos   : tt=%.3f\n",tt);
    
    /* fixed mode */
    if (rtk->opt.mode==PMODE_FIXED) {
        for (i=0;i<3;i++) initx(rtk,rtk->opt.ru[i],1E-8,i);
        return;
    }
    /* initialize position for first epoch */
    if (norm(rtk->x,3)<=0.0) {
        for (i=0;i<3;i++) initx(rtk,rtk->sol.rr[i],VAR_POS,i);
        if (rtk->opt.dynamics) {
            for (i=3;i<6;i++) initx(rtk,rtk->sol.rr[i],VAR_VEL,i);
            for (i=6;i<9;i++) initx(rtk,1E-6,VAR_ACC,i);
        }
    }
    /* static mode */
    if (rtk->opt.mode==PMODE_STATIC) return;
    
    /* kinmatic mode without dynamics */
    if (!rtk->opt.dynamics) {
        for (i=0;i<3;i++) initx(rtk,rtk->sol.rr[i],VAR_POS,i);
        return;
    }
    /* check variance of estimated postion */
    for (i=0;i<3;i++) var+=rtk->P[i+i*rtk->nx];
    var/=3.0;
    
    if (var>VAR_POS) {
        /* reset position with large variance */
        for (i=0;i<3;i++) initx(rtk,rtk->sol.rr[i],VAR_POS,i);
        for (i=3;i<6;i++) initx(rtk,rtk->sol.rr[i],VAR_VEL,i);
        for (i=6;i<9;i++) initx(rtk,1E-6,VAR_ACC,i);
        trace(2,"reset rtk position due to large variance: var=%.3f\n",var);
        return;
    }
    /* generate valid state index */
    ix=imat(rtk->nx,1);
    for (i=nx=0;i<rtk->nx;i++) {
        if (rtk->x[i]!=0.0&&rtk->P[i+i*rtk->nx]>0.0) ix[nx++]=i;
    }
    if (nx<9) {
        free(ix);
        return;
    }
    /* state transition of position/velocity/acceleration */
    F=eye(nx); P=mat(nx,nx); FP=mat(nx,nx); x=mat(nx,1); xp=mat(nx,1);
    
    for (i=0;i<6;i++) {
        F[i+(i+3)*nx]=tt;
    }
    for (i=0;i<3;i++) {
        F[i+(i+6)*nx]=SQR(tt)/2.0;
    }
    for (i=0;i<nx;i++) {
        x[i]=rtk->x[ix[i]];
        for (j=0;j<nx;j++) {
            P[i+j*nx]=rtk->P[ix[i]+ix[j]*rtk->nx];
        }
    }
    /* x=F*x, P=F*P*F+Q */
    matmul("NN",nx,1,nx,1.0,F,x,0.0,xp);
    matmul("NN",nx,nx,nx,1.0,F,P,0.0,FP);
    matmul("NT",nx,nx,nx,1.0,FP,F,0.0,P);
    
    for (i=0;i<nx;i++) {
        rtk->x[ix[i]]=xp[i];
        for (j=0;j<nx;j++) {
            rtk->P[ix[i]+ix[j]*rtk->nx]=P[i+j*nx];
        }
    }
    /* process noise added to only acceleration */
    Q[0]=Q[4]=SQR(rtk->opt.prn[3])*fabs(tt);
    Q[8]=SQR(rtk->opt.prn[4])*fabs(tt);
    ecef2pos(rtk->x,pos);
    covecef(pos,Q,Qv);
    for (i=0;i<3;i++) for (j=0;j<3;j++) {
        rtk->P[i+6+(j+6)*rtk->nx]+=Qv[i+j*3];
    }
    free(ix); free(F); free(P); free(FP); free(x); free(xp);
}
/* temporal update of ionospheric parameters ---------------------------------*/
static void udion(rtk_t *rtk, double tt, double bl, const int *sat, int ns)
{
    double el,fact;
    int i,j;
    
    trace(3,"udion   : tt=%.3f bl=%.0f ns=%d\n",tt,bl,ns);
    
    for (i=1;i<=MAXSAT;i++) {
        j=II(i,&rtk->opt);
        if (rtk->x[j]!=0.0&&
            rtk->ssat[i-1].outc[0]>GAP_RESION&&rtk->ssat[i-1].outc[1]>GAP_RESION)
            rtk->x[j]=0.0;
    }
    for (i=0;i<ns;i++) {
        j=II(sat[i],&rtk->opt);
        
        if (rtk->x[j]==0.0) {
            initx(rtk,1E-6,SQR(rtk->opt.std[1]*bl/1E4),j);
        }
        else {
            /* elevation dependent factor of process noise */
            el=rtk->ssat[sat[i]-1].azel[1];
            fact=cos(el);
            rtk->P[j+j*rtk->nx]+=SQR(rtk->opt.prn[1]*bl/1E4*fact)*fabs(tt);
        }
    }
}
/* temporal update of tropospheric parameters --------------------------------*/
static void udtrop(rtk_t *rtk, double tt, double bl)
{
    int i,j,k;
    
    trace(3,"udtrop  : tt=%.3f\n",tt);
    
    for (i=0;i<2;i++) {
        j=IT(i,&rtk->opt);
        
        if (rtk->x[j]==0.0) {
            initx(rtk,INIT_ZWD,SQR(rtk->opt.std[2]),j); /* initial zwd */
            
            if (rtk->opt.tropopt>=TROPOPT_ESTG) {
                for (k=0;k<2;k++) initx(rtk,1E-6,VAR_GRA,++j);
            }
        }
        else {
            rtk->P[j+j*rtk->nx]+=SQR(rtk->opt.prn[2])*fabs(tt);
            
            if (rtk->opt.tropopt>=TROPOPT_ESTG) {
                for (k=0;k<2;k++) {
                    rtk->P[++j*(1+rtk->nx)]+=SQR(rtk->opt.prn[2]*0.3)*fabs(tt);
                }
            }
        }
    }
}
/* temporal update of receiver h/w biases ------------------------------------*/
static void udrcvbias(rtk_t *rtk, double tt)
{
    int i,j;
    
    trace(3,"udrcvbias: tt=%.3f\n",tt);
    
    for (i=0;i<NFREQGLO;i++) {
        j=IL(i,&rtk->opt);
        
        if (rtk->x[j]==0.0) {
            initx(rtk,1E-6,VAR_HWBIAS,j);
        }
        /* hold to fixed solution */
        else if (rtk->nfix>=rtk->opt.minfix&&rtk->sol.ratio>rtk->opt.thresar[0]) {
            initx(rtk,rtk->xa[j],rtk->Pa[j+j*rtk->na],j);
        }
        else {
            rtk->P[j+j*rtk->nx]+=SQR(PRN_HWBIAS)*fabs(tt);
        }
    }
}
/* detect cycle slip by LLI --------------------------------------------------*/
static void detslp_ll(rtk_t *rtk, const obsd_t *obs, int i, int rcv)
{
    uint32_t slip,LLI;
    int f,p,sat=obs[i].sat,nf=rtk->opt.nf;
    
    trace(3,"detslp_ll: i=%d rcv=%d\n",i,rcv);
    
    for (f=0;f<nf;f++) {
        p=selfreqidx(obs+i,nf,f,rtk->opt.freqopt);
        if (p<0) continue;
        
        if (obs[i].L[p]==0.0||
            fabs(timediff(obs[i].time,rtk->ssat[sat-1].pt[rcv-1][f]))<DTTOL) {
            continue;
        }
        /* restore previous LLI */
        if (rcv==1) LLI=getbitu(&rtk->ssat[sat-1].slip[f],0,2); /* rover */
        else        LLI=getbitu(&rtk->ssat[sat-1].slip[f],2,2); /* base  */
        
        /* detect slip by cycle slip flag in LLI */
        if (rtk->tt>=0.0) { /* forward */
            if (obs[i].LLI[p]&1) {
                errmsg(rtk,"slip detected forward  (sat=%2d rcv=%d F=%d LLI=%x)\n",
                       sat,rcv,f+1,obs[i].LLI[p]);
            }
            slip=obs[i].LLI[p];
        }
        else { /* backward */
            if (LLI&1) {
                errmsg(rtk,"slip detected backward (sat=%2d rcv=%d F=%d LLI=%x)\n",
                       sat,rcv,f+1,LLI);
            }
            slip=LLI;
        }
        /* detect slip by parity unknown flag transition in LLI */
        if (((LLI&2)&&!(obs[i].LLI[p]&2))||(!(LLI&2)&&(obs[i].LLI[p]&2))) {
            errmsg(rtk,"slip detected half-cyc (sat=%2d rcv=%d F=%d LLI=%x->%x)\n",
                   sat,rcv,f+1,LLI,obs[i].LLI[p]);
            slip|=1;
        }
        /* save current LLI */
        if (rcv==1) setbitu(&rtk->ssat[sat-1].slip[f],0,2,obs[i].LLI[p]);
        else        setbitu(&rtk->ssat[sat-1].slip[f],2,2,obs[i].LLI[p]);
        
        /* save slip and half-cycle valid flag */
        rtk->ssat[sat-1].slip[f]|=(uint8_t)slip;
        rtk->ssat[sat-1].half[f]=(obs[i].LLI[p]&2)?0:1;
    }
}
/* detect cycle slip by geometry free phase jump -----------------------------*/
static void detslp_gf(rtk_t *rtk, const obsd_t *obs, int i, int j,
                      const nav_t *nav)
{
    int k,sat=obs[i].sat;
    double g0,g1;
    
    trace(3,"detslp_gf: i=%d j=%d\n",i,j);
    
    for (k=1;k<rtk->opt.nf;k++) {
        if ((g1=gfobs(obs,i,j,rtk->opt.nf,k,rtk->opt.freqopt,nav))==0.0) continue;
         
        g0=rtk->ssat[sat-1].gf[k-1];
        rtk->ssat[sat-1].gf[k-1]=g1;
         
        if (g0!=0.0&&fabs(g1-g0)>rtk->opt.thresslip) {
            rtk->ssat[sat-1].slip[0]|=1;
            rtk->ssat[sat-1].slip[k]|=1;
            errmsg(rtk,"slip detected GF jump (sat=%2d L1-L%d GF=%.3f %.3f)\n",
                   sat,k+1,g0,g1);
        }
    }
}
/* detect cycle slip by doppler and phase difference -------------------------*/
static void detslp_dop(rtk_t *rtk, const obsd_t *obs, int i, int rcv,
                       const nav_t *nav)
{
#if 0 /* detection with doppler disabled because of clock-jump issue (v.2.3.0) */
    int f,sat=obs[i].sat;
    double tt,dph,dpt,lam,thres;
    
    trace(3,"detslp_dop: i=%d rcv=%d\n",i,rcv);
    
    for (f=0;f<rtk->opt.nf;f++) {
        if (obs[i].L[f]==0.0||obs[i].D[f]==0.0||rtk->ph[rcv-1][sat-1][f]==0.0) {
            continue;
        }
        if (fabs(tt=timediff(obs[i].time,rtk->pt[rcv-1][sat-1][f]))<DTTOL) continue;
        if ((lam=nav->lam[sat-1][f])<=0.0) continue;
        
        /* cycle slip threshold (cycle) */
        thres=MAXACC*tt*tt/2.0/lam+rtk->opt.err[4]*fabs(tt)*4.0;
        
        /* phase difference and doppler x time (cycle) */
        dph=obs[i].L[f]-rtk->ph[rcv-1][sat-1][f];
        dpt=-obs[i].D[f]*tt;
        
        if (fabs(dph-dpt)<=thres) continue;
        
        rtk->slip[sat-1][f]|=1;
        
        errmsg(rtk,"slip detected (sat=%2d rcv=%d L%d=%.3f %.3f thres=%.3f)\n",
               sat,rcv,f+1,dph,dpt,thres);
    }
#endif
}
/* temporal update of phase biases -------------------------------------------*/
static void udbias(rtk_t *rtk, double tt, const obsd_t *obs, const int *sat,
                   const int *iu, const int *ir, int ns, const nav_t *nav)
{
    double cp,pr,cp1,cp2,pr1,pr2,*bias,*mw,*mwf,offset,freqi,freq1,freq2,C1,C2;
    int i,j,k,slip,reset,nf=NF(&rtk->opt);
    int pnf=rtk->opt.nf; /* frequency plan for selfreqidx (2 in IFLC) */
    
    trace(3,"udbias  : tt=%.3f ns=%d\n",tt,ns);
    
    for (i=0;i<ns;i++) {
        
        /* detect cycle slip by LLI */
        for (k=0;k<rtk->opt.nf;k++) rtk->ssat[sat[i]-1].slip[k]&=0xFC;
        detslp_ll(rtk,obs,iu[i],1);
        detslp_ll(rtk,obs,ir[i],2);
        
        /* detect cycle slip by geometry-free phase jump */
        detslp_gf(rtk,obs,iu[i],ir[i],nav);
        
        /* detect cycle slip by doppler and phase difference */
        detslp_dop(rtk,obs,iu[i],1,nav);
        detslp_dop(rtk,obs,ir[i],2,nav);
        
        /* update half-cycle valid flag */
        for (k=0;k<nf;k++) {
            int pk=selfreqidx(obs+iu[i],pnf,k,rtk->opt.freqopt);
            int qk=selfreqidx(obs+ir[i],pnf,k,rtk->opt.freqopt);
            rtk->ssat[sat[i]-1].half[k]=pk>=0&&qk>=0&&
                !((obs[iu[i]].LLI[pk]&2)||(obs[ir[i]].LLI[qk]&2));
        }
    }
    for (k=0;k<nf;k++) {
        /* reset phase-bias if instantaneous AR or expire obs outage counter */
        for (i=1;i<=MAXSAT;i++) {
            
            reset=++rtk->ssat[i-1].outc[k]>(uint32_t)rtk->opt.maxout;
            
            if (rtk->opt.modear==ARMODE_INST&&rtk->x[IB(i,k,&rtk->opt)]!=0.0) {
                initx(rtk,0.0,0.0,IB(i,k,&rtk->opt));
            }
            else if (reset&&rtk->x[IB(i,k,&rtk->opt)]!=0.0) {
                initx(rtk,0.0,0.0,IB(i,k,&rtk->opt));
                trace(3,"udbias : obs outage counter overflow (sat=%3d L%d n=%d)\n",
                      i,k+1,rtk->ssat[i-1].outc[k]);
                rtk->ssat[i-1].outc[k]=0;
            }
            if (rtk->opt.modear!=ARMODE_INST&&reset) {
                rtk->ssat[i-1].lock[k]=-rtk->opt.minlock;
            }
        }
        /* reset phase-bias if detecting cycle slip */
        for (i=0;i<ns;i++) {
            j=IB(sat[i],k,&rtk->opt);
            rtk->P[j+j*rtk->nx]+=rtk->opt.prn[0]*rtk->opt.prn[0]*fabs(tt);
            slip=rtk->ssat[sat[i]-1].slip[k];
            if (rtk->opt.ionoopt==IONOOPT_IFLC) slip|=rtk->ssat[sat[i]-1].slip[1];
            if (rtk->opt.modear==ARMODE_INST||!(slip&1)) continue;
            rtk->x[j]=0.0;
            rtk->ssat[sat[i]-1].lock[k]=-rtk->opt.minlock;
        }
        bias=zeros(ns,1); mw=zeros(ns,1); mwf=zeros(ns,2);
        
        /* estimate approximate phase-bias by phase - code */
        for (i=j=0,offset=0.0;i<ns;i++) {
            int pk=selfreqidx(obs+iu[i],pnf,k,rtk->opt.freqopt);
            int qk=selfreqidx(obs+ir[i],pnf,k,rtk->opt.freqopt);
            
            if (rtk->opt.ionoopt!=IONOOPT_IFLC) {
                if (pk<0||qk<0) continue;
                cp=sdobs(obs,iu[i],ir[i],pk,qk,1); /* cycle */
                pr=sdobs(obs,iu[i],ir[i],pk,qk,0);
                freqi=sat2freq(sat[i],obs[iu[i]].code[pk],nav);
                if (cp==0.0||pr==0.0||freqi==0.0) continue;
                
                bias[i]=cp-pr*freqi/CLIGHT;
            }
            else {
                /* iono-free: always uses the two primary slots (0 and 1) */
                int p0=selfreqidx(obs+iu[i],pnf,0,rtk->opt.freqopt);
                int p1=selfreqidx(obs+iu[i],pnf,1,rtk->opt.freqopt);
                int q0=selfreqidx(obs+ir[i],pnf,0,rtk->opt.freqopt);
                int q1=selfreqidx(obs+ir[i],pnf,1,rtk->opt.freqopt);
                if (p0<0||p1<0||q0<0||q1<0) continue;
                cp1=sdobs(obs,iu[i],ir[i],p0,q0,1);
                cp2=sdobs(obs,iu[i],ir[i],p1,q1,1);
                pr1=sdobs(obs,iu[i],ir[i],p0,q0,0);
                pr2=sdobs(obs,iu[i],ir[i],p1,q1,0);
                freq1=sat2freq(sat[i],obs[iu[i]].code[p0],nav);
                freq2=sat2freq(sat[i],obs[iu[i]].code[p1],nav);
                if (cp1==0.0||cp2==0.0||pr1==0.0||pr2==0.0||freq1==0.0||freq2<=0.0) continue;
                
                C1= SQR(freq1)/(SQR(freq1)-SQR(freq2));
                C2=-SQR(freq2)/(SQR(freq1)-SQR(freq2));
                bias[i]=(C1*cp1*CLIGHT/freq1+C2*cp2*CLIGHT/freq2)-(C1*pr1+C2*pr2);
                
                /* SD MW wide-lane (cycle), skipped if half-cycle unresolved */
                if (!((obs[iu[i]].LLI[p0]|obs[iu[i]].LLI[p1]|
                       obs[ir[i]].LLI[q0]|obs[ir[i]].LLI[q1])&2)) {
                    mw[i]=cp1-cp2-(freq1*pr1+freq2*pr2)/(freq1+freq2)*
                          (freq1-freq2)/CLIGHT;
                    if (mw[i]==0.0) mw[i]=1E-9;
                    mwf[i*2]=freq1; mwf[i*2+1]=freq2;
                }
            }
            if (rtk->x[IB(sat[i],k,&rtk->opt)]!=0.0) {
                offset+=bias[i]-rtk->x[IB(sat[i],k,&rtk->opt)];
                j++;
            }
        }
        /* correct phase-bias offset to enssure phase-code coherency */
        if (j>0) {
            for (i=1;i<=MAXSAT;i++) {
                if (rtk->x[IB(i,k,&rtk->opt)]!=0.0) rtk->x[IB(i,k,&rtk->opt)]+=offset/j;
            }
        }
        /* set initial states of phase-bias */
        for (i=0;i<ns;i++) {
            if (bias[i]==0.0||rtk->x[IB(sat[i],k,&rtk->opt)]!=0.0) continue;
            initx(rtk,bias[i],SQR(rtk->opt.std[0]),IB(sat[i],k,&rtk->opt));
            
            /* new phase-bias: restart MW wide-lane average */
            rtk->ssat[sat[i]-1].wln=0;
            rtk->ssat[sat[i]-1].wlm=rtk->ssat[sat[i]-1].wlv=0.0;
        }
        /* update SD MW wide-lane average (Welford) for iono-free AR */
        for (i=0;i<ns&&rtk->opt.ionoopt==IONOOPT_IFLC;i++) {
            ssat_t *ss=rtk->ssat+sat[i]-1;
            double d;
            if (mw[i]==0.0||rtk->x[IB(sat[i],k,&rtk->opt)]==0.0) continue;
            
            /* signal/frequency pair changed: restart average (no mixing of
               wide-lane wavelengths) */
            if (ss->wln>0&&(ss->wlf[0]!=mwf[i*2]||ss->wlf[1]!=mwf[i*2+1])) {
                trace(3,"udbias : MW wide-lane freq changed sat=%d\n",sat[i]);
                ss->wln=0; ss->wlm=ss->wlv=0.0;
            }
            ss->wlf[0]=mwf[i*2]; ss->wlf[1]=mwf[i*2+1];
            
            /* tracked time of arc: a gap adds at most one correlation time (one
               independent sample). absolute value for backward processing */
            if (ss->wln==0) ss->wlarc=0.0;
            else {
                double dt=fabs(timediff(obs[iu[i]].time,ss->wlt));
                ss->wlarc+=MIN(dt,MAXV(iflc_wltau,IFLC_WLTAU));
            }
            ss->wlt=obs[iu[i]].time;
            d=mw[i]-ss->wlm;
            ss->wln++;
            ss->wlm+=d/ss->wln;
            ss->wlv+=d*(mw[i]-ss->wlm);
        }
        free(bias); free(mw); free(mwf);
    }
}
/* temporal update of states --------------------------------------------------*/
static void udstate(rtk_t *rtk, const obsd_t *obs, const int *sat,
                    const int *iu, const int *ir, int ns, const nav_t *nav)
{
    double tt=rtk->tt,bl,dr[3];
    
    trace(3,"udstate : ns=%d\n",ns);
    
    /* temporal update of position/velocity/acceleration */
    udpos(rtk,tt);
    
    /* temporal update of ionospheric parameters */
    if (rtk->opt.ionoopt>=IONOOPT_EST) {
        bl=baseline(rtk->x,rtk->rb,dr);
        udion(rtk,tt,bl,sat,ns);
    }
    /* temporal update of tropospheric parameters */
    if (rtk->opt.tropopt>=TROPOPT_EST) {
        udtrop(rtk,tt,bl);
    }
    /* temporal update of eceiver h/w bias */
    if (rtk->opt.glomodear==2&&(rtk->opt.navsys&SYS_GLO)) {
        udrcvbias(rtk,tt);
    }
    /* temporal update of phase-bias */
    if (rtk->opt.mode>PMODE_DGPS) {
        udbias(rtk,tt,obs,sat,iu,ir,ns,nav);
    }
}
/* UD (undifferenced) phase/code residual for satellite ----------------------*/
static void zdres_sat(int base, double r, const obsd_t *obs, const nav_t *nav,
                      const double *azel, const double *dant,
                      const prcopt_t *opt, double *y, double *freq)
{
    double freq1,freq2,C1,C2,dant_if;
    int i,j,nf=NF(opt),sys=satsys(obs->sat,NULL);
    
    if (opt->ionoopt==IONOOPT_IFLC) { /* iono-free linear combination */
        int p0=selfreqidx(obs,opt->nf,0,opt->freqopt);
        int p1=selfreqidx(obs,opt->nf,1,opt->freqopt);
        int b0,b1;
        if (p0<0||p1<0) return;
        freq1=sat2freq(obs->sat,obs->code[p0],nav);
        freq2=sat2freq(obs->sat,obs->code[p1],nav);
        if (freq1==0.0||freq2==0.0) return;
        
        if (testsnr(base,0,azel[1],obs->SNR[p0]*SNR_UNIT,&opt->snrmask)||
            testsnr(base,1,azel[1],obs->SNR[p1]*SNR_UNIT,&opt->snrmask)) return;
        
        C1= SQR(freq1)/(SQR(freq1)-SQR(freq2));
        C2=-SQR(freq2)/(SQR(freq1)-SQR(freq2));
        b0=code2idx(sys,obs->code[p0]);
        b1=code2idx(sys,obs->code[p1]);
        if (b0<0||b0>=NFREQ||b1<0||b1>=NFREQ) return;
        dant_if=C1*dant[b0]+C2*dant[b1];
        
        if (obs->L[p0]!=0.0&&obs->L[p1]!=0.0) {
            y[0]=C1*obs->L[p0]*CLIGHT/freq1+C2*obs->L[p1]*CLIGHT/freq2-r-dant_if;
        }
        if (obs->P[p0]!=0.0&&obs->P[p1]!=0.0) {
            y[1]=C1*obs->P[p0]+C2*obs->P[p1]-r-dant_if;
        }
        freq[0]=1.0;
    }
    else {
        for (i=0;i<nf;i++) {
            int p=selfreqidx(obs,opt->nf,i,opt->freqopt);
            if (p<0) continue;
            if ((freq[i]=sat2freq(obs->sat,obs->code[p],nav))==0.0) continue;
            
            /* check SNR mask */
            if (testsnr(base,i,azel[1],obs->SNR[p]*SNR_UNIT,&opt->snrmask)) {
                continue;
            }
            /* residuals = observable - pseudorange */
            j=code2idx(sys,obs->code[p]);
            if (j<0||j>=NFREQ) continue;
            if (obs->L[p]!=0.0) y[i   ]=obs->L[p]*CLIGHT/freq[i]-r-dant[j];
            if (obs->P[p]!=0.0) y[i+nf]=obs->P[p]               -r-dant[j];
        }
    }
}
/* UD (undifferenced) phase/code residuals -----------------------------------*/
static int zdres(int base, const obsd_t *obs, int n, const double *rs,
                 const double *dts, const double *var, const int *svh,
                 const nav_t *nav, const double *rr, const prcopt_t *opt,
                 int index, double *y, double *e, double *azel, double *freq)
{
    double r,rr_[3],pos[3],dant[NFREQ]={0},disp[3];
    double zhd,zazel[]={0.0,90.0*D2R};
    int i,nf=NF(opt);
    
    trace(3,"zdres   : n=%d\n",n);
    
    for (i=0;i<n*nf*2;i++) y[i]=0.0;
    
    if (norm(rr,3)<=0.0) return 0; /* no receiver position */
    
    for (i=0;i<3;i++) rr_[i]=rr[i];
    
    /* earth tide correction */
    if (opt->tidecorr) {
        tidedisp(gpst2utc(obs[0].time),rr_,opt->tidecorr,&nav->erp,
                 opt->odisp[base],disp);
        for (i=0;i<3;i++) rr_[i]+=disp[i];
    }
    ecef2pos(rr_,pos);
    
    for (i=0;i<n;i++) {
        /* compute geometric-range and azimuth/elevation angle */
        if ((r=geodist(rs+i*6,rr_,e+i*3))<=0.0) continue;
        if (satazel(pos,e+i*3,azel+i*2)<opt->elmin) continue;
        
        /* excluded satellite? */
        if (satexclude(obs[i].sat,var[i],svh[i],opt)) continue;
        
        /* satellite clock-bias */
        r+=-CLIGHT*dts[i*2];
        
        /* troposphere delay model (hydrostatic) */
        zhd=tropmodel(obs[0].time,pos,zazel,0.0);
        r+=tropmapf(obs[i].time,pos,azel+i*2,NULL)*zhd;
        
        /* receiver antenna phase center correction */
        antmodel(opt->pcvr+index,opt->antdel[index],azel+i*2,opt->posopt[1],
                 dant);
        
        /* UD phase/code residual for satellite */
        zdres_sat(base,r,obs+i,nav,azel+i*2,dant,opt,y+i*nf*2,freq+i*nf);
    }
    trace(4,"rr_=%.3f %.3f %.3f\n",rr_[0],rr_[1],rr_[2]);
    trace(4,"pos=%.9f %.9f %.3f\n",pos[0]*R2D,pos[1]*R2D,pos[2]);
    for (i=0;i<n;i++) {
        trace(4,"sat=%2d %13.3f %13.3f %13.3f %13.10f %6.1f %5.1f\n",
              obs[i].sat,rs[i*6],rs[1+i*6],rs[2+i*6],dts[i*2],azel[i*2]*R2D,
              azel[1+i*2]*R2D);
    }
    trace(4,"y=\n"); tracemat(4,y,nf*2,n,13,3);
    
    return 1;
}
/* test valid observation data -----------------------------------------------*/
static int validobs(int i, int j, int f, int nf, double *y)
{
    /* if no phase observable, psudorange is also unusable */
    return y[f+i*nf*2]!=0.0&&y[f+j*nf*2]!=0.0&&
           (f<nf||(y[f-nf+i*nf*2]!=0.0&&y[f-nf+j*nf*2]!=0.0));
}
/* DD (double-differenced) measurement error covariance ----------------------*/
static void ddcov(const int *nb, int n, const double *Ri, const double *Rj,
                  int nv, double *R)
{
    int i,j,k=0,b;
    
    trace(3,"ddcov   : n=%d\n",n);
    
    for (i=0;i<nv*nv;i++) R[i]=0.0;
    for (b=0;b<n;k+=nb[b++]) {
        
        for (i=0;i<nb[b];i++) for (j=0;j<nb[b];j++) {
            R[k+i+(k+j)*nv]=Ri[k+i]+(i==j?Rj[k+i]:0.0);
        }
    }
    trace(5,"R=\n"); tracemat(5,R,nv,nv,8,6);
}
/* baseline length constraint ------------------------------------------------*/
static int constbl(rtk_t *rtk, const double *x, const double *P, double *v,
                   double *H, double *Ri, double *Rj, int index)
{
    const double thres=0.1; /* threshold for nonliearity (v.2.3.0) */
    double xb[3],b[3],bb,var=0.0;
    int i;
     
    trace(3,"constbl : \n");
    
    /* no constraint */
    if (rtk->opt.baseline[0]<=0.0) return 0;
    
    /* time-adjusted baseline vector and length */
    for (i=0;i<3;i++) {
        xb[i]=rtk->rb[i];
        b[i]=x[i]-xb[i];
    }
    bb=norm(b,3);
    
    /* approximate variance of solution */
    if (P) {
        for (i=0;i<3;i++) var+=P[i+i*rtk->nx];
        var/=3.0;
    }
    /* check nonlinearity */
    if (var>SQR(thres*bb)) {
        trace(3,"constbl : equation nonlinear (bb=%.3f var=%.3f)\n",bb,var);
        return 0;
    }
    /* constraint to baseline length */
    v[index]=rtk->opt.baseline[0]-bb;
    if (H) {
        for (i=0;i<3;i++) H[i+index*rtk->nx]=b[i]/bb;
    }
    Ri[index]=0.0;
    Rj[index]=SQR(rtk->opt.baseline[1]);
    
    trace(4,"baseline len   v=%13.3f R=%8.6f %8.6f\n",v[index],Ri[index],Rj[index]);
    
    return 1;
}
/* precise tropspheric model -------------------------------------------------*/
static double prectrop(gtime_t time, const double *pos, int r,
                       const double *azel, const prcopt_t *opt, const double *x,
                       double *dtdx)
{
    double m_w=0.0,cotz,grad_n,grad_e;
    int i=IT(r,opt);
    
    /* wet mapping function */
    tropmapf(time,pos,azel,&m_w);
    
    if (opt->tropopt>=TROPOPT_ESTG&&azel[1]>0.0) {
        
        /* m_w=m_0+m_0*cot(el)*(Gn*cos(az)+Ge*sin(az)): ref [6] */
        cotz=1.0/tan(azel[1]);
        grad_n=m_w*cotz*cos(azel[0]);
        grad_e=m_w*cotz*sin(azel[0]);
        m_w+=grad_n*x[i+1]+grad_e*x[i+2];
        dtdx[1]=grad_n*x[i];
        dtdx[2]=grad_e*x[i];
    }
    else dtdx[1]=dtdx[2]=0.0;
    dtdx[0]=m_w;
    return m_w*x[i];
}
/* test satellite system (m=0:GPS/SBS,1:GLO,2:GAL,3:BDS,4:QZS,5:IRN) ---------*/
static int test_sys(int sys, int m)
{
    switch (sys) {
        case SYS_GPS: return m==0;
        case SYS_SBS: return m==0;
        case SYS_GLO: return m==1;
        case SYS_GAL: return m==2;
        case SYS_CMP: return m==3;
        case SYS_QZS: return m==4;
        case SYS_IRN: return m==5;
    }
    return 0;
}
/* DD (double-differenced) phase/code residuals ------------------------------*/
static int ddres(rtk_t *rtk, const nav_t *nav, double dt, const double *x,
                 const double *P, const int *sat, double *y, double *e,
                 double *azel, double *freq, const int *iu, const int *ir,
                 int ns, double *v, double *H, double *R, int *vflg)
{
    prcopt_t *opt=&rtk->opt;
    double bl,dr[3],posu[3],posr[3],didxi=0.0,didxj=0.0,*im;
    double *tropr,*tropu,*dtdxr,*dtdxu,*Ri,*Rj,freqi,freqj,*Hi=NULL;
    int i,j,k,m,f,nv=0,nb[6*NFREQ*2+2]={0},b=0,sysi,sysj,nf=NF(opt);
    
    trace(3,"ddres   : dt=%.1f nx=%d ns=%d\n",dt,rtk->nx,ns);
    
    bl=baseline(x,rtk->rb,dr);
    ecef2pos(x,posu); ecef2pos(rtk->rb,posr);
    
    Ri=mat(ns*nf*2+2,1); Rj=mat(ns*nf*2+2,1); im=mat(ns,1);
    tropu=mat(ns,1); tropr=mat(ns,1); dtdxu=mat(ns,3); dtdxr=mat(ns,3);
    
    for (i=0;i<MAXSAT;i++) for (j=0;j<NFREQ;j++) {
        rtk->ssat[i].resp[j]=rtk->ssat[i].resc[j]=0.0;
    }
    /* compute factors of ionospheric and tropospheric delay */
    for (i=0;i<ns;i++) {
        if (opt->ionoopt>=IONOOPT_EST) {
            im[i]=(ionmapf(posu,azel+iu[i]*2)+ionmapf(posr,azel+ir[i]*2))/2.0;
        }
        if (opt->tropopt>=TROPOPT_EST) {
            tropu[i]=prectrop(rtk->sol.time,posu,0,azel+iu[i]*2,opt,x,dtdxu+i*3);
            tropr[i]=prectrop(rtk->sol.time,posr,1,azel+ir[i]*2,opt,x,dtdxr+i*3);
        }
    }
    for (m=0;m<6;m++) /* m=0:GPS/SBS,1:GLO,2:GAL,3:BDS,4:QZS,5:IRN */
    
    for (f=opt->mode>PMODE_DGPS?0:nf;f<nf*2;f++) {
        
        /* search reference satellite with highest elevation */
        for (i=-1,j=0;j<ns;j++) {
            sysi=rtk->ssat[sat[j]-1].sys;
            if (!test_sys(sysi,m)) continue;
            if (!validobs(iu[j],ir[j],f,nf,y)) continue;
            if (i<0||azel[1+iu[j]*2]>=azel[1+iu[i]*2]) i=j;
        }
        if (i<0) continue;
        
        /* make DD (double difference) */
        for (j=0;j<ns;j++) {
            if (i==j) continue;
            sysi=rtk->ssat[sat[i]-1].sys;
            sysj=rtk->ssat[sat[j]-1].sys;
            freqi=freq[f%nf+iu[i]*nf];
            freqj=freq[f%nf+iu[j]*nf];
            if (!test_sys(sysj,m)) continue;
            if (!validobs(iu[j],ir[j],f,nf,y)) continue;
            
            if (H) {
                Hi=H+nv*rtk->nx;
                for (k=0;k<rtk->nx;k++) Hi[k]=0.0;
            }
            /* DD residual */
            v[nv]=(y[f+iu[i]*nf*2]-y[f+ir[i]*nf*2])-
                  (y[f+iu[j]*nf*2]-y[f+ir[j]*nf*2]);
            
            /* partial derivatives by rover position */
            if (H) {
                for (k=0;k<3;k++) {
                    Hi[k]=-e[k+iu[i]*3]+e[k+iu[j]*3];
                }
            }
            /* DD ionospheric delay term */
            if (opt->ionoopt==IONOOPT_EST) {
                didxi=(f<nf?-1.0:1.0)*im[i]*SQR(FREQ1/freqi);
                didxj=(f<nf?-1.0:1.0)*im[j]*SQR(FREQ1/freqj);
                v[nv]-=didxi*x[II(sat[i],opt)]-didxj*x[II(sat[j],opt)];
                if (H) {
                    Hi[II(sat[i],opt)]= didxi;
                    Hi[II(sat[j],opt)]=-didxj;
                }
            }
            /* DD tropospheric delay term */
            if (opt->tropopt==TROPOPT_EST||opt->tropopt==TROPOPT_ESTG) {
                v[nv]-=(tropu[i]-tropu[j])-(tropr[i]-tropr[j]);
                for (k=0;k<(opt->tropopt<TROPOPT_ESTG?1:3);k++) {
                    if (!H) continue;
                    Hi[IT(0,opt)+k]= (dtdxu[k+i*3]-dtdxu[k+j*3]);
                    Hi[IT(1,opt)+k]=-(dtdxr[k+i*3]-dtdxr[k+j*3]);
                }
            }
            /* DD phase-bias term */
            if (f<nf) {
                if (opt->ionoopt!=IONOOPT_IFLC) {
                    v[nv]-=CLIGHT/freqi*x[IB(sat[i],f,opt)]-
                           CLIGHT/freqj*x[IB(sat[j],f,opt)];
                    if (H) {
                        Hi[IB(sat[i],f,opt)]= CLIGHT/freqi;
                        Hi[IB(sat[j],f,opt)]=-CLIGHT/freqj;
                    }
                }
                else {
                    v[nv]-=x[IB(sat[i],f,opt)]-x[IB(sat[j],f,opt)];
                    if (H) {
                        Hi[IB(sat[i],f,opt)]= 1.0;
                        Hi[IB(sat[j],f,opt)]=-1.0;
                    }
                }
            }
            if (f<nf) rtk->ssat[sat[j]-1].resc[f   ]=v[nv];
            else      rtk->ssat[sat[j]-1].resp[f-nf]=v[nv];
            
            /* test innovation */
            if (opt->maxinno>0.0&&fabs(v[nv])>opt->maxinno) {
                if (f<nf) {
                    rtk->ssat[sat[i]-1].rejc[f]++;
                    rtk->ssat[sat[j]-1].rejc[f]++;
                }
                errmsg(rtk,"outlier rejected (sat=%3d-%3d %s%d v=%.3f)\n",
                       sat[i],sat[j],f<nf?"L":"P",f%nf+1,v[nv]);
                continue;
            }
            /* SD (single-differenced) measurement error variances */
            Ri[nv]=varerr(sat[i],sysi,azel[1+iu[i]*2],bl,dt,f,opt);
            Rj[nv]=varerr(sat[j],sysj,azel[1+iu[j]*2],bl,dt,f,opt);
            
            /* set valid data flags */
            if (opt->mode>PMODE_DGPS) {
                if (f<nf) rtk->ssat[sat[i]-1].vsat[f]=rtk->ssat[sat[j]-1].vsat[f]=1;
            }
            else {
                rtk->ssat[sat[i]-1].vsat[f-nf]=rtk->ssat[sat[j]-1].vsat[f-nf]=1;
            }
            trace(4,"sat=%3d-%3d %s%d v=%13.3f R=%8.6f %8.6f\n",sat[i],
                  sat[j],f<nf?"L":"P",f%nf+1,v[nv],Ri[nv],Rj[nv]);
            
            vflg[nv++]=(sat[i]<<16)|(sat[j]<<8)|((f<nf?0:1)<<4)|(f%nf);
            nb[b]++;
        }
        b++;
    }
    /* end of system loop */
    
    /* baseline length constraint for moving baseline */
    if (opt->mode==PMODE_MOVEB&&constbl(rtk,x,P,v,H,Ri,Rj,nv)) {
        vflg[nv++]=3<<4;
        nb[b++]++;
    }
    if (H) {trace(5,"H=\n"); tracemat(5,H,rtk->nx,nv,7,4);}
    
    /* DD measurement error covariance */
    ddcov(nb,b,Ri,Rj,nv,R);
    
    free(Ri); free(Rj); free(im);
    free(tropu); free(tropr); free(dtdxu); free(dtdxr);
    
    return nv;
}
/* time-interpolation of residuals (for post-processing) ---------------------*/
static double intpres(gtime_t time, const obsd_t *obs, int n, const nav_t *nav,
                      rtk_t *rtk, double *y)
{
    static obsd_t obsb[MAXOBS];
    static double yb[MAXOBS*NFREQ*2],rs[MAXOBS*6],dts[MAXOBS*2],var[MAXOBS];
    static double e[MAXOBS*3],azel[MAXOBS*2],freq[MAXOBS*NFREQ];
    static int nb=0,svh[MAXOBS*2];
    prcopt_t *opt=&rtk->opt;
    double tt=timediff(time,obs[0].time),ttb,*p,*q;
    int i,j,k,nf=NF(opt);
    
    trace(3,"intpres : n=%d tt=%.1f\n",n,tt);
    
    if (nb==0||fabs(tt)<DTTOL) {
        nb=n; for (i=0;i<n;i++) obsb[i]=obs[i];
        return tt;
    }
    ttb=timediff(time,obsb[0].time);
    if (fabs(ttb)>opt->maxtdiff*2.0||ttb==tt) return tt;
    
    satposs(time,obsb,nb,nav,opt->sateph,rs,dts,var,svh);
    
    if (!zdres(1,obsb,nb,rs,dts,var,svh,nav,rtk->rb,opt,1,yb,e,azel,freq)) {
        return tt;
    }
    for (i=0;i<n;i++) {
        for (j=0;j<nb;j++) if (obsb[j].sat==obs[i].sat) break;
        if (j>=nb) continue;
        for (k=0,p=y+i*nf*2,q=yb+j*nf*2;k<nf*2;k++,p++,q++) {
            if (*p==0.0||*q==0.0) *p=0.0; else *p=(ttb*(*p)-tt*(*q))/(ttb-tt);
        }
    }
    return fabs(ttb)>fabs(tt)?ttb:tt;
}
/* index for SD to DD transformation matrix D --------------------------------*/
static int ddidx(rtk_t *rtk, int *ix)
{
    int i,j,k,m,f,nb=0,na=rtk->na,nf=NF(&rtk->opt),nofix;
    
    trace(3,"ddidx   :\n");
    
    for (i=0;i<MAXSAT;i++) for (j=0;j<NFREQ;j++) {
        rtk->ssat[i].fix[j]=0;
    }
    for (m=0;m<6;m++) { /* m=0:GPS/SBS,1:GLO,2:GAL,3:BDS,4:QZS,5:IRN */
        
        nofix=(m==1&&rtk->opt.glomodear==0)||(m==3&&rtk->opt.bdsmodear==0);
        
        for (f=0,k=na;f<nf;f++,k+=MAXSAT) {
            
            for (i=k;i<k+MAXSAT;i++) {
                if (rtk->x[i]==0.0||!test_sys(rtk->ssat[i-k].sys,m)||
                    !rtk->ssat[i-k].vsat[f]||!rtk->ssat[i-k].half[f]) {
                    continue;
                }
                if (rtk->ssat[i-k].lock[f]>0&&!(rtk->ssat[i-k].slip[f]&2)&&
                    rtk->ssat[i-k].azel[1]>=rtk->opt.elmaskar&&!nofix) {
                    rtk->ssat[i-k].fix[f]=2; /* fix */
                    break;
                }
                else rtk->ssat[i-k].fix[f]=1;
            }
            if (i>=k+MAXSAT) continue; /* no reference satellite */
            
            for (j=k;j<k+MAXSAT;j++) {
                if (i==j||rtk->x[j]==0.0||!test_sys(rtk->ssat[j-k].sys,m)||
                    !rtk->ssat[j-k].vsat[f]) {
                    continue;
                }
                if (rtk->ssat[j-k].lock[f]>0&&!(rtk->ssat[j-k].slip[f]&2)&&
                    rtk->ssat[i-k].vsat[f]&&
                    rtk->ssat[j-k].azel[1]>=rtk->opt.elmaskar&&!nofix) {
                    ix[nb*2  ]=i; /* state index of ref bias */
                    ix[nb*2+1]=j; /* state index of target bias */
                    nb++;
                    rtk->ssat[j-k].fix[f]=2; /* fix */
                }
                else rtk->ssat[j-k].fix[f]=1;
            }
        }
    }
    return nb;
}
/* restore SD (single-differenced) ambiguity ---------------------------------*/
static void restamb(rtk_t *rtk, const double *bias, int nb, double *xa)
{
    int i,n,m,f,index[MAXSAT],nv=0,nf=NF(&rtk->opt);
    
    trace(3,"restamb :\n");
    
    for (i=0;i<rtk->nx;i++) xa[i]=rtk->x [i];
    for (i=0;i<rtk->na;i++) xa[i]=rtk->xa[i];
    
    for (m=0;m<6;m++) for (f=0;f<nf;f++) { /* same systems as ddidx() */
        
        for (n=i=0;i<MAXSAT;i++) {
            if (!test_sys(rtk->ssat[i].sys,m)||rtk->ssat[i].fix[f]!=2) {
                continue;
            }
            index[n++]=IB(i+1,f,&rtk->opt);
        }
        if (n<2) continue;
        
        xa[index[0]]=rtk->x[index[0]];
        
        for (i=1;i<n;i++) {
            xa[index[i]]=xa[index[0]]-bias[nv++];
        }
    }
}
/* hold integer ambiguity ----------------------------------------------------*/
static void holdamb(rtk_t *rtk, const double *xa)
{
    double *v,*H,*R;
    int i,n,m,f,info,index[MAXSAT],nb=rtk->nx-rtk->na,nv=0,nf=NF(&rtk->opt);
    
    trace(3,"holdamb :\n");
    
    v=mat(nb,1); H=zeros(nb,rtk->nx);
    
    for (m=0;m<6;m++) for (f=0;f<nf;f++) { /* same systems as ddidx() */
        
        for (n=i=0;i<MAXSAT;i++) {
            if (!test_sys(rtk->ssat[i].sys,m)||rtk->ssat[i].fix[f]!=2||
                rtk->ssat[i].azel[1]<rtk->opt.elmaskhold) {
                continue;
            }
            index[n++]=IB(i+1,f,&rtk->opt);
            rtk->ssat[i].fix[f]=3; /* hold */
        }
        /* constraint to fixed ambiguity */
        for (i=1;i<n;i++) {
            v[nv]=(xa[index[0]]-xa[index[i]])-(rtk->x[index[0]]-rtk->x[index[i]]);
            
            H[index[0]+nv*rtk->nx]= 1.0;
            H[index[i]+nv*rtk->nx]=-1.0;
            nv++;
        }
    }
    if (nv>0) {
        R=zeros(nv,nv);
        for (i=0;i<nv;i++) R[i+i*nv]=VAR_HOLDAMB;
        
        /* update states with constraints */
        if ((info=filter(rtk->x,rtk->P,H,v,R,rtk->nx,nv))) {
            errmsg(rtk,"filter error (info=%d)\n",info);
        }
        free(R);
    }
    free(v); free(H);
}
/* mark ssat[].fix[] flags for ambiguities referenced by rows of H -----------
 * val=2: mark as validated/fixed by this stage's LAMBDA solve
 * val=1: mark as float (candidate considered but not part of the validated set) */
static void mark_fix_from_H(rtk_t *rtk, const double *H, int n_c, int nx, int val)
{
    int r,c,na=rtk->na,sat,f;
    for (r=0;r<n_c;r++) {
        for (c=na;c<nx;c++) {
            if (fabs(H[c+r*nx])<0.5) continue;
            f=(c-na)/MAXSAT;
            sat=(c-na)%MAXSAT+1;
            if (f>=0&&f<NFREQ&&sat>0&&sat<=MAXSAT) rtk->ssat[sat-1].fix[f]=val;
        }
    }
}
/* solve integer ambiguity constraint update --------------------------------*/
static int solve_lambda_constraint(rtk_t *rtk, const char *name, int nx, int n_c, const double *H, double *x, double *P, double threshold)
{
    double *y;
    double *Qc;
    double *b;
    double *dy;
    double *PH_T;
    double *K;
    double *dx;
    double *HP;
    double *KHP;
    double s[2];
    int i,j,r,c,info,stat=0;
    extern int partial_ar;
    
    if (n_c<2) {
        printf("%s AR: count=%d (too few ambiguities, skipped)\n", name, n_c);
        return 0;
    }
    
    y=mat(n_c,1);
    Qc=mat(n_c,n_c);
    b=mat(n_c,2);
    dy=mat(n_c,1);
    PH_T=mat(nx,n_c);
    K=mat(nx,n_c);
    dx=mat(nx,1);
    HP=mat(n_c,nx);
    KHP=mat(nx,nx);
    
    /* y = H * x */
    matmul("TN",n_c, 1,nx, 1.0,H,x,0.0,y);
    
    /* PH_T = P * H^T */
    matmul("NN",nx,n_c,nx, 1.0,P,H,0.0,PH_T);
    
    /* Qc = H * PH_T */
    matmul("TN",n_c,n_c,nx, 1.0,H,PH_T,0.0,Qc);
    
    /* regularize Qc to ensure positive-definiteness and prevent LD factorization error */
    for (i=0;i<n_c;i++) {
        Qc[i+i*n_c]+=1e-4;
    }
    
    
    /* solve LAMBDA */
    if (!(info=lambda(n_c,2,y,Qc,b,s))) {
        double ratio = s[0]>0 ? s[1]/s[0] : 999.9;
        printf("%s AR: count=%d, ratio=%.2f (threshold=%.2f)%s\n", 
               name, n_c, ratio, threshold, ratio >= threshold ? " - FIXED" : "");
        if (s[0]<=0.0||s[1]/s[0]>=threshold) {
            /* dy = y - b */
            for (i=0;i<n_c;i++) {
                dy[i]=y[i]-b[i];
            }
            /* invert Qc */
            if (!matinv(Qc,n_c)) {
                /* K = PH_T * Qc^-1 */
                matmul("NN",nx,n_c,n_c,1.0,PH_T,Qc,0.0,K);
                /* dx = K * dy */
                matmul("NN",nx,1,n_c,1.0,K,dy,0.0,dx);
                /* update state: x = x - dx */
                for (i=0;i<nx;i++) {
                    x[i]-=dx[i];
                }
                /* HP = H * P */
                matmul("TN",n_c,nx,nx, 1.0,H,P,0.0,HP);
                /* KHP = K * HP */
                matmul("NN",nx,nx,n_c,1.0,K,HP,0.0,KHP);
                /* update covariance: P = P - KHP */
                for (i=0;i<nx*nx;i++) {
                    P[i]-=KHP[i];
                }
                /* force symmetry and positive-definiteness of P */
                for (r=0; r<nx; r++) {
                    for (c=0; c<r; c++) {
                        double val = 0.5 * (P[r + c*nx] + P[c + r*nx]);
                        P[r + c*nx] = P[c + r*nx] = val;
                    }
                }
                for (r=0; r<nx; r++) {
                    P[r + r*nx] += 1e-6;
                    if (P[r + r*nx] < 1e-6) P[r + r*nx] = 1e-6;
                }
                mark_fix_from_H(rtk,H,n_c,nx,2);
                stat=1;
            }
        }
        else if (partial_ar) {
            int k, r, c, info_sub, stat_sub=0;
            int *sort_idx = imat(n_c, 1);
            double *var_val = mat(n_c, 1);
            
            for (i=0;i<n_c;i++) {
                var_val[i] = Qc[i + i*n_c];
                sort_idx[i] = i;
            }
            
            for (r=0;r<n_c-1;r++) {
                for (c=r+1;c<n_c;c++) {
                    if (var_val[sort_idx[r]] > var_val[sort_idx[c]]) {
                        int tmp = sort_idx[r];
                        sort_idx[r] = sort_idx[c];
                        sort_idx[c] = tmp;
                    }
                }
            }
            
            /* min subset size (opt->minfix is the hold count, not a size) */
            int min_k = par_minamb < 2 ? 2 : par_minamb;
            
            for (k=n_c-1; k>=min_k; k--) {
                double *H_sub = zeros(k, nx);
                double *y_sub = mat(k, 1);
                double *Q_sub = mat(k, k);
                double *b_sub = mat(k, 2);
                double s_sub[2];
                double *dy_sub = mat(k, 1);
                double *PH_T_sub = mat(nx, k);
                double *K_sub = mat(nx, k);
                double *dx_sub = mat(nx, 1);
                double *HP_sub = mat(k, nx);
                double *KHP_sub = mat(nx, nx);
                int *sub_idx = imat(k, 1);
                
                /* Copy first k elements of sort_idx and sort them ascending to preserve original order */
                for (r=0; r<k; r++) sub_idx[r] = sort_idx[r];
                for (r=0; r<k-1; r++) {
                    for (c=r+1; c<k; c++) {
                        if (sub_idx[r] > sub_idx[c]) {
                            int tmp = sub_idx[r];
                            sub_idx[r] = sub_idx[c];
                            sub_idx[c] = tmp;
                        }
                    }
                }
                
                for (r=0; r<k; r++) {
                    memcpy(H_sub + r*nx, H + sub_idx[r]*nx, sizeof(double)*nx);
                }
                
                matmul("TN", k,  1, nx,  1.0, H_sub, x, 0.0, y_sub);
                matmul("NN", nx, k, nx,  1.0, P, H_sub, 0.0, PH_T_sub);
                matmul("TN", k, k, nx,  1.0, H_sub, PH_T_sub, 0.0, Q_sub);
                
                for (r=0; r<k; r++) Q_sub[r+r*k] += 1e-4;
                
                if (!(info_sub = lambda(k, 2, y_sub, Q_sub, b_sub, s_sub))) {
                    double ratio_sub = s_sub[0]>0 ? s_sub[1]/s_sub[0] : 999.9;
                    double par_threshold = threshold * 1.5;
                    if (par_threshold < 3.5) par_threshold = 3.5;
                    printf("  Partial AR %s: subset_size=%d, ratio=%.2f (threshold=%.2f)%s\n",
                           name, k, ratio_sub, par_threshold, ratio_sub >= par_threshold ? " - FIXED" : "");
                    if (s_sub[0]<=0.0||s_sub[1]/s_sub[0]>=par_threshold) {
                        for (r=0; r<k; r++) {
                            dy_sub[r] = y_sub[r] - b_sub[r];
                        }
                        if (!matinv(Q_sub, k)) {
                            matmul("NN", nx, k, k, 1.0, PH_T_sub, Q_sub, 0.0, K_sub);
                            matmul("NN", nx, 1, k, 1.0, K_sub, dy_sub, 0.0, dx_sub);
                            for (r=0; r<nx; r++) x[r] -= dx_sub[r];
                            
                            matmul("TN", k, nx, nx,  1.0, H_sub, P, 0.0, HP_sub);
                            matmul("NN", nx, nx, k, 1.0, K_sub, HP_sub, 0.0, KHP_sub);
                            for (r=0; r<nx*nx; r++) P[r] -= KHP_sub[r];
                            /* force symmetry and positive-definiteness of P */
                            for (r=0; r<nx; r++) {
                                for (c=0; c<r; c++) {
                                    double val = 0.5 * (P[r + c*nx] + P[c + r*nx]);
                                    P[r + c*nx] = P[c + r*nx] = val;
                                }
                            }
                            for (r=0; r<nx; r++) {
                                P[r + r*nx] += 1e-6;
                                if (P[r + r*nx] < 1e-6) P[r + r*nx] = 1e-6;
                            }

                            /* downgrade all original candidates, then promote the surviving subset */
                            mark_fix_from_H(rtk,H,n_c,nx,1);
                            mark_fix_from_H(rtk,H_sub,k,nx,2);

                            stat_sub = k;
                        }
                    }
                }

                free(H_sub); free(y_sub); free(Q_sub); free(b_sub); free(dy_sub);
                free(PH_T_sub); free(K_sub); free(dx_sub); free(HP_sub); free(KHP_sub);
                free(sub_idx);

                if (stat_sub > 0) break;
            }

            free(sort_idx); free(var_val);
            if (stat_sub > 0) stat=1; /* free buffers below */
        }
    } else {
        printf("%s AR: count=%d, ratio=failed (info=%d)\n", name, n_c, info);
    }
    
    free(y); free(Qc); free(b); free(dy); free(PH_T); free(K); free(dx); free(HP); free(KHP);
    return stat;
}

/* solve integer ambiguity constraint update for NL (Narrow Lane) -----------*/
static int solve_lambda_constraint_NL(rtk_t *rtk, int nx, int n_c, const double *H, double *x, double *P, double threshold, double *bias, double *s)
{
    double *y;
    double *Qc;
    double *b;
    double *dy;
    double *PH_T;
    double *K;
    double *dx;
    double *HP;
    double *KHP;
    int i,j,r,c,info,stat=0;
    extern int partial_ar;

    if (n_c<2) {
        printf("NL AR: count=%d (too few ambiguities, skipped)\n", n_c);
        return 0;
    }
    
    y=mat(n_c,1);
    Qc=mat(n_c,n_c);
    b=mat(n_c,2);
    dy=mat(n_c,1);
    PH_T=mat(nx,n_c);
    K=mat(nx,n_c);
    dx=mat(nx,1);
    HP=mat(n_c,nx);
    KHP=mat(nx,nx);
    
    /* y = H * x */
    matmul("TN",n_c, 1,nx, 1.0,H,x,0.0,y);
    
    /* PH_T = P * H^T */
    matmul("NN",nx,n_c,nx, 1.0,P,H,0.0,PH_T);
    
    /* Qc = H * PH_T */
    matmul("TN",n_c,n_c,nx, 1.0,H,PH_T,0.0,Qc);
    
    /* regularize Qc to ensure positive-definiteness and prevent LD factorization error */
    for (i=0;i<n_c;i++) {
        Qc[i+i*n_c]+=1e-4;
    }
    
    /* solve LAMBDA */
    if (!(info=lambda(n_c,2,y,Qc,b,s))) {
        double ratio = s[0]>0 ? s[1]/s[0] : 999.9;
        printf("NL AR: count=%d, ratio=%.2f (threshold=%.2f)%s\n",
               n_c, ratio, threshold, ratio >= threshold ? " - FIXED" : "");
        if (s[0]<=0.0||s[1]/s[0]>=threshold) {
            /* dy = y - b */
            for (i=0;i<n_c;i++) {
                bias[i]=b[i];
                dy[i]=y[i]-b[i];
            }
            /* invert Qc */
            if (!matinv(Qc,n_c)) {
                /* K = PH_T * Qc^-1 */
                matmul("NN",nx,n_c,n_c,1.0,PH_T,Qc,0.0,K);
                /* dx = K * dy */
                matmul("NN",nx,1,n_c,1.0,K,dy,0.0,dx);
                /* update state: x = x - dx */
                for (i=0;i<nx;i++) {
                    x[i]-=dx[i];
                }
                /* HP = H * P */
                matmul("TN",n_c,nx,nx, 1.0,H,P,0.0,HP);
                /* KHP = K * HP */
                matmul("NN",nx,nx,n_c,1.0,K,HP,0.0,KHP);
                /* update covariance: P = P - KHP */
                for (i=0;i<nx*nx;i++) {
                    P[i]-=KHP[i];
                }
                /* force symmetry and positive-definiteness of P */
                for (r=0; r<nx; r++) {
                    for (c=0; c<r; c++) {
                        double val = 0.5 * (P[r + c*nx] + P[c + r*nx]);
                        P[r + c*nx] = P[c + r*nx] = val;
                    }
                }
                for (r=0; r<nx; r++) {
                    P[r + r*nx] += 1e-6;
                    if (P[r + r*nx] < 1e-6) P[r + r*nx] = 1e-6;
                }
                mark_fix_from_H(rtk,H,n_c,nx,2);
                stat=n_c; /* all n_c candidates were fixed */
            }
        }
        else if (partial_ar) {
            int k, r, c, info_sub, stat_sub=0;
            int *sort_idx = imat(n_c, 1);
            double *var_val = mat(n_c, 1);
            
            trace(3, "solve_lambda_constraint_NL: validation failed (ratio=%.2f), trying Partial AR...\n", s[1]/s[0]);
            
            for (i=0;i<n_c;i++) {
                var_val[i] = Qc[i + i*n_c];
                sort_idx[i] = i;
            }
            
            for (r=0;r<n_c-1;r++) {
                for (c=r+1;c<n_c;c++) {
                    if (var_val[sort_idx[r]] > var_val[sort_idx[c]]) {
                        int tmp = sort_idx[r];
                        sort_idx[r] = sort_idx[c];
                        sort_idx[c] = tmp;
                    }
                }
            }
            
            /* min subset size (opt->minfix is the hold count, not a size) */
            int min_k = par_minamb < 2 ? 2 : par_minamb;
            
            for (k=n_c-1; k>=min_k; k--) {
                double *H_sub = zeros(k, nx);
                double *y_sub = mat(k, 1);
                double *Q_sub = mat(k, k);
                double *b_sub = mat(k, 2);
                double s_sub[2];
                double *dy_sub = mat(k, 1);
                double *PH_T_sub = mat(nx, k);
                double *K_sub = mat(nx, k);
                double *dx_sub = mat(nx, 1);
                double *HP_sub = mat(k, nx);
                double *KHP_sub = mat(nx, nx);
                int *sub_idx = imat(k, 1);
                
                /* Copy first k elements of sort_idx and sort them ascending to preserve original order */
                for (r=0; r<k; r++) sub_idx[r] = sort_idx[r];
                for (r=0; r<k-1; r++) {
                    for (c=r+1; c<k; c++) {
                        if (sub_idx[r] > sub_idx[c]) {
                            int tmp = sub_idx[r];
                            sub_idx[r] = sub_idx[c];
                            sub_idx[c] = tmp;
                        }
                    }
                }
                
                for (r=0; r<k; r++) {
                    memcpy(H_sub + r*nx, H + sub_idx[r]*nx, sizeof(double)*nx);
                }
                
                matmul("TN", k,  1, nx,  1.0, H_sub, x, 0.0, y_sub);
                matmul("NN", nx, k, nx,  1.0, P, H_sub, 0.0, PH_T_sub);
                matmul("TN", k, k, nx,  1.0, H_sub, PH_T_sub, 0.0, Q_sub);
                
                for (r=0; r<k; r++) Q_sub[r+r*k] += 1e-4;
                
                if (!(info_sub = lambda(k, 2, y_sub, Q_sub, b_sub, s_sub))) {
                    double ratio_sub = s_sub[0]>0 ? s_sub[1]/s_sub[0] : 999.9;
                    double par_threshold = threshold * 1.5;
                    if (par_threshold < 3.5) par_threshold = 3.5;
                    printf("  Partial AR NL: subset_size=%d, ratio=%.2f (threshold=%.2f)%s\n",
                           k, ratio_sub, par_threshold, ratio_sub >= par_threshold ? " - FIXED" : "");
                    if (s_sub[0]<=0.0||s_sub[1]/s_sub[0]>=par_threshold) {
                        trace(3, "Partial AR: validation ok for subset size %d (ratio=%.2f)\n", k, s_sub[1]/s_sub[0]);
                        
                        for (r=0; r<k; r++) {
                            bias[r] = b_sub[r];
                            dy_sub[r] = y_sub[r] - b_sub[r];
                        }
                        
                        if (!matinv(Q_sub, k)) {
                            matmul("NN", nx, k, k, 1.0, PH_T_sub, Q_sub, 0.0, K_sub);
                            matmul("NN", nx, 1, k, 1.0, K_sub, dy_sub, 0.0, dx_sub);
                            for (r=0; r<nx; r++) x[r] -= dx_sub[r];
                            
                            matmul("TN", k, nx, nx,  1.0, H_sub, P, 0.0, HP_sub);
                            matmul("NN", nx, nx, k, 1.0, K_sub, HP_sub, 0.0, KHP_sub);
                            for (r=0; r<nx*nx; r++) P[r] -= KHP_sub[r];
                            /* force symmetry and positive-definiteness of P */
                            for (r=0; r<nx; r++) {
                                for (c=0; c<r; c++) {
                                    double val = 0.5 * (P[r + c*nx] + P[c + r*nx]);
                                    P[r + c*nx] = P[c + r*nx] = val;
                                }
                            }
                            for (r=0; r<nx; r++) {
                                P[r + r*nx] += 1e-6;
                                if (P[r + r*nx] < 1e-6) P[r + r*nx] = 1e-6;
                            }
                            
                            /* downgrade all original NL candidates, then promote the surviving subset
                             * (scoped to the frequencies actually referenced by H/H_sub - leaves
                             * EWL/WL fix flags set by earlier stages untouched) */
                            mark_fix_from_H(rtk,H,n_c,nx,1);
                            mark_fix_from_H(rtk,H_sub,k,nx,2);

                            s[0] = s_sub[0];
                            s[1] = s_sub[1];
                            stat_sub = k;
                        }
                    }
                }
                
                free(H_sub); free(y_sub); free(Q_sub); free(b_sub); free(dy_sub);
                free(PH_T_sub); free(K_sub); free(dx_sub); free(HP_sub); free(KHP_sub);
                free(sub_idx);
                
                if (stat_sub > 0) break;
            }
            
            free(sort_idx); free(var_val);
            if (stat_sub > 0) stat=stat_sub; /* free buffers below */
        }
    } else {
        printf("NL AR: count=%d, ratio=failed (info=%d)\n", n_c, info);
    }
    
    free(y); free(Qc); free(b); free(dy); free(PH_T); free(K); free(dx); free(HP); free(KHP);
    return stat;
}

/* resolve integer ambiguity by multi-step (EWL -> WL -> NL) -----------------*/
static int resamb_multistep(rtk_t *rtk, double *bias, double *xa)
{
    prcopt_t *opt=&rtk->opt;
    int i,j,m,nf=NF(opt);
    int nx=rtk->nx,na=rtk->na;
    double *x_temp, *P_temp;
    int nb_idx;
    int *ix_dd;
    int ref_sat;
    int n_c=0;
    
#define VALID_AMB(s,f) (rtk->x[IB(s,f,opt)]!=0.0 && rtk->ssat[(s)-1].lock[f]>=10)

    trace(3,"resamb_multistep: nx=%d modear=%d\n",nx,opt->modear);
    
    /* We still call ddidx to identify which ambiguities are eligible for fixing */
    ix_dd=imat(nx,2);
    if ((nb_idx=ddidx(rtk,ix_dd))<=0) {
        free(ix_dd);
        return 0;
    }
    free(ix_dd);
    
    /* Allocate temporary state vector and covariance */
    x_temp=mat(nx,1);
    P_temp=mat(nx,nx);
    memcpy(x_temp,rtk->x,sizeof(double)*nx);
    memcpy(P_temp,rtk->P,sizeof(double)*nx*nx);
    
    /* ---------------------------------------------------- */
    /* Step 1: EWL (Extra-Wide Lane) AR (only if TCAR and nf>=3) */
    /* ---------------------------------------------------- */
    if (opt->modear==ARMODE_TCAR&&nf>=3) {
        n_c=0;
        /* Count EWL combinations */
        for (m=0;m<6;m++) {
            double max_el = -999.0;
            ref_sat=-1;
            for (i=0;i<MAXSAT;i++) {
                if (test_sys(rtk->ssat[i].sys,m)&&rtk->ssat[i].fix[1]==2&&rtk->ssat[i].fix[2]==2) {
                    if (VALID_AMB(i+1,1)&&VALID_AMB(i+1,2)) {
                        if (rtk->ssat[i].azel[1] > max_el) {
                            max_el = rtk->ssat[i].azel[1];
                            ref_sat = i+1;
                        }
                    }
                }
            }
            if (ref_sat<0) continue;
            
            for (i=0;i<MAXSAT;i++) {
                if (i+1==ref_sat) continue;
                if (test_sys(rtk->ssat[i].sys,m)&&rtk->ssat[i].fix[1]==2&&rtk->ssat[i].fix[2]==2) {
                    if (VALID_AMB(i+1,1)&&VALID_AMB(i+1,2)) {
                        n_c++;
                    }
                }
            }
        }
        
        if (n_c>0) {
            double *H=zeros(n_c,nx);
            int idx=0;
            for (m=0;m<6;m++) {
                double max_el = -999.0;
                ref_sat=-1;
                for (i=0;i<MAXSAT;i++) {
                    if (test_sys(rtk->ssat[i].sys,m)&&rtk->ssat[i].fix[1]==2&&rtk->ssat[i].fix[2]==2) {
                        if (VALID_AMB(i+1,1)&&VALID_AMB(i+1,2)) {
                            if (rtk->ssat[i].azel[1] > max_el) {
                                max_el = rtk->ssat[i].azel[1];
                                ref_sat = i+1;
                            }
                        }
                    }
                }
                if (ref_sat<0) continue;
                
                for (i=0;i<MAXSAT;i++) {
                    if (i+1==ref_sat) continue;
                    if (test_sys(rtk->ssat[i].sys,m)&&rtk->ssat[i].fix[1]==2&&rtk->ssat[i].fix[2]==2) {
                        if (VALID_AMB(i+1,1)&&VALID_AMB(i+1,2)) {
                            H[IB(ref_sat,1,opt)+idx*nx]= 1.0;
                            H[IB(ref_sat,2,opt)+idx*nx]=-1.0;
                            H[IB(i+1,1,opt)    +idx*nx]=-1.0;
                            H[IB(i+1,2,opt)    +idx*nx]= 1.0;
                            idx++;
                        }
                    }
                }
            }
            
            if (!solve_lambda_constraint(rtk,"EWL",nx,n_c,H,x_temp,P_temp,opt->thresar[0])) {
                trace(2,"resamb_multistep: EWL AR validation failed\n");
                free(H); free(x_temp); free(P_temp);
                return 0;
            }
            free(H);
            

        }
    }
    
    /* ---------------------------------------------------- */
    /* Step 2: WL (Wide Lane) AR (if TCAR or WLNL and nf>=2) */
    /* ---------------------------------------------------- */
    if ((opt->modear==ARMODE_TCAR||opt->modear==ARMODE_WLNL)&&nf>=2) {
        n_c=0;
        /* Count WL combinations */
        for (m=0;m<6;m++) {
            double max_el = -999.0;
            ref_sat=-1;
            for (i=0;i<MAXSAT;i++) {
                if (test_sys(rtk->ssat[i].sys,m)&&rtk->ssat[i].fix[0]==2&&rtk->ssat[i].fix[1]==2) {
                    if (VALID_AMB(i+1,0)&&VALID_AMB(i+1,1)) {
                        if (rtk->ssat[i].azel[1] > max_el) {
                            max_el = rtk->ssat[i].azel[1];
                            ref_sat = i+1;
                        }
                    }
                }
            }
            if (ref_sat<0) continue;
            
            for (i=0;i<MAXSAT;i++) {
                if (i+1==ref_sat) continue;
                if (test_sys(rtk->ssat[i].sys,m)&&rtk->ssat[i].fix[0]==2&&rtk->ssat[i].fix[1]==2) {
                    if (VALID_AMB(i+1,0)&&VALID_AMB(i+1,1)) {
                        n_c++;
                    }
                }
            }
        }
        
        if (n_c>0) {
            double *H=zeros(n_c,nx);
            int idx=0;
            for (m=0;m<6;m++) {
                double max_el = -999.0;
                ref_sat=-1;
                for (i=0;i<MAXSAT;i++) {
                    if (test_sys(rtk->ssat[i].sys,m)&&rtk->ssat[i].fix[0]==2&&rtk->ssat[i].fix[1]==2) {
                        if (VALID_AMB(i+1,0)&&VALID_AMB(i+1,1)) {
                            if (rtk->ssat[i].azel[1] > max_el) {
                                max_el = rtk->ssat[i].azel[1];
                                ref_sat = i+1;
                            }
                        }
                    }
                }
                if (ref_sat<0) continue;
                
                for (i=0;i<MAXSAT;i++) {
                    if (i+1==ref_sat) continue;
                    if (test_sys(rtk->ssat[i].sys,m)&&rtk->ssat[i].fix[0]==2&&rtk->ssat[i].fix[1]==2) {
                        if (VALID_AMB(i+1,0)&&VALID_AMB(i+1,1)) {
                            H[IB(ref_sat,0,opt)+idx*nx]= 1.0;
                            H[IB(ref_sat,1,opt)+idx*nx]=-1.0;
                            H[IB(i+1,0,opt)    +idx*nx]=-1.0;
                            H[IB(i+1,1,opt)    +idx*nx]= 1.0;
                            idx++;
                        }
                    }
                }
            }
            
            if (!solve_lambda_constraint(rtk,"WL",nx,n_c,H,x_temp,P_temp,opt->thresar[0])) {
                trace(2,"resamb_multistep: WL AR validation failed\n");
                free(H); free(x_temp); free(P_temp);
                return 0;
            }
            free(H);
            

        }
    }
    
    /* ---------------------------------------------------- */
    /* Step 3: NL (Narrow Lane) AR */
    /* ---------------------------------------------------- */
    {
        double s[2];
        n_c=0;
        /* Count NL combinations */
        for (m=0;m<6;m++) {
            double max_el = -999.0;
            ref_sat=-1;
            for (i=0;i<MAXSAT;i++) {
                if (test_sys(rtk->ssat[i].sys,m)&&rtk->ssat[i].fix[0]==2) {
                    if (VALID_AMB(i+1,0)) {
                        if (rtk->ssat[i].azel[1] > max_el) {
                            max_el = rtk->ssat[i].azel[1];
                            ref_sat = i+1;
                        }
                    }
                }
            }
            if (ref_sat<0) continue;
            
            for (i=0;i<MAXSAT;i++) {
                if (i+1==ref_sat) continue;
                if (test_sys(rtk->ssat[i].sys,m)&&rtk->ssat[i].fix[0]==2) {
                    if (VALID_AMB(i+1,0)) {
                        n_c++;
                    }
                }
            }
        }
        
        if (n_c>0) {
            double *H=zeros(n_c,nx);
            int idx=0;
            for (m=0;m<6;m++) {
                double max_el = -999.0;
                ref_sat=-1;
                for (i=0;i<MAXSAT;i++) {
                    if (test_sys(rtk->ssat[i].sys,m)&&rtk->ssat[i].fix[0]==2) {
                        if (VALID_AMB(i+1,0)) {
                            if (rtk->ssat[i].azel[1] > max_el) {
                                max_el = rtk->ssat[i].azel[1];
                                ref_sat = i+1;
                            }
                        }
                    }
                }
                if (ref_sat<0) continue;
                
                for (i=0;i<MAXSAT;i++) {
                    if (i+1==ref_sat) continue;
                    if (test_sys(rtk->ssat[i].sys,m)&&rtk->ssat[i].fix[0]==2) {
                        if (VALID_AMB(i+1,0)) {
                            H[IB(ref_sat,0,opt)+idx*nx]= 1.0;
                            H[IB(i+1,0,opt)    +idx*nx]=-1.0;
                            idx++;
                        }
                    }
                }
            }
            
            {
                int nl_fixed=solve_lambda_constraint_NL(rtk,nx,n_c,H,x_temp,P_temp,opt->thresar[0],bias,s);
                if (!nl_fixed) {
                    trace(2,"resamb_multistep: NL AR validation failed\n");
                    free(H); free(x_temp); free(P_temp);
                    return 0;
                }
                /* report how many NL ambiguities actually got fixed (may be less than the
                 * n_c candidates considered if partial AR reduced the set) */
                n_c=nl_fixed;
            }
            free(H);

            rtk->sol.ratio=s[0]>0?(float)(s[1]/s[0]):0.0f;
            if (rtk->sol.ratio>999.9) rtk->sol.ratio=999.9f;
        }
        else {
            free(x_temp); free(P_temp);
            return 0;
        }
    }
    
    /* Copy fixed parameters to rtk->xa and rtk->Pa */
    for (i=0;i<na;i++) {
        rtk->xa[i]=x_temp[i];
        for (j=0;j<na;j++) rtk->Pa[i+j*na]=P_temp[i+j*nx];
    }
    
    /* Copy full fixed state to xa */
    memcpy(xa,x_temp,sizeof(double)*nx);

    /* NOTE: rtk->x/rtk->P (the float filter state) are intentionally left untouched here,
     * matching resamb_LAMBDA's convention. x_temp/P_temp hold the fixed-hypothesis result
     * for this epoch's reported solution only; committing them into the persistent float
     * state would corrupt the filter on a false fix, since the float solution's own
     * uncertainty would be destroyed with no way to recover on a later epoch. The fixed
     * ambiguities are instead re-applied to the float state deliberately via holdamb()
     * once opt->minfix consecutive fixes have accumulated. */

    free(x_temp); free(P_temp);
    return n_c;
}

/* partial AR of iono-free narrow-lane ---------------------------------------
* drop DD ambiguities of the lowest-elevation target satellites one by one and
* search the subset by LAMBDA with a stricter ratio threshold (same rules as
* the partial AR of standard LAMBDA). On success the per-pair arrays (sel,lam,
* cw,nw,y), Qb (n x n) and Qab (na x n) are compacted in place to the subset
* and b holds the fixed NL ambiguities. return subset size (0: failed)
*-----------------------------------------------------------------------------*/
/* bootstrapped success rate of NL ambiguities ------------------------------
* P=prod(2*Phi(1/(2*sigma_i|I))-1) on the Z-decorrelated covariance inflated by
* iflc_nlqfact^2 (float covariance of iono-free filter is optimistic: time-
* correlated code multipath, unmodeled orbit/troposphere errors)
* args   : int    n     I   number of ambiguities
*          double *Q    I   covariance of float NL ambiguities (cycle^2)
* return : success rate (0-1), 1 if iflc_nlpsucc<=0 (disabled)
*-----------------------------------------------------------------------------*/
static double nlsucc(int n, const double *Q)
{
    double *Z,*ZQ,*Qz,ps=1.0,f2=SQR(iflc_nlqfact<1.0?1.0:iflc_nlqfact),a;
    int i,j,k;
    
    if (iflc_nlpsucc<=0.0) return 1.0;
    if (n<=0) return 0.0;
    Z=mat(n,n); ZQ=mat(n,n); Qz=mat(n,n);
    if (lambda_reduction(n,Q,Z)) {
        free(Z); free(ZQ); free(Qz);
        return 0.0;
    }
    matmul("TN",n,n,n,1.0,Z,Q,0.0,ZQ);
    matmul("NN",n,n,n,1.0,ZQ,Z,0.0,Qz);
    
    /* sequential conditional variances from the last ambiguity to the first as
       LD() in lambda.c: the reduction puts the most precise one last (in-place
       Qz = U*D*U') */
    for (j=n-1;j>=0;j--) {
        for (k=j+1;k<n;k++) Qz[j+j*n]-=SQR(Qz[j+k*n])*Qz[k+k*n];
        if (Qz[j+j*n]<=0.0) {ps=0.0; break;}
        for (i=0;i<j;i++) {
            a=Qz[i+j*n];
            for (k=j+1;k<n;k++) a-=Qz[i+k*n]*Qz[j+k*n]*Qz[k+k*n];
            Qz[i+j*n]=a/Qz[j+j*n];
        }
        ps*=erf(1.0/(2.0*sqrt(2.0*f2*Qz[j+j*n])));
    }
    free(Z); free(ZQ); free(Qz);
    return ps;
}
static int parnl_iflc(rtk_t *rtk, int n, const int *ix, int *sel, double *lam,
                      double *cw, double *nw, double *y, double *yb,
                      const double *Qn, double *Qb, double *Qab, double *b)
{
    prcopt_t *opt=&rtk->opt;
    double *el,*ys,*Qs,*bs,s[2],thres;
    int i,j,k,m,t,mmin,na=rtk->na,*ord,*idx,stat=0;
    
    /* opt->minfix is the hold count, not a satellite count */
    mmin=iflc_nlminfix<2?2:iflc_nlminfix;
    if (n-1<mmin) return 0;
    
    thres=opt->thresar[0]*1.5;
    if (thres<3.5) thres=3.5;
    
    el=mat(n,1); ord=imat(n,1); idx=imat(n,1);
    ys=mat(n,1); Qs=mat(n,n); bs=mat(n,2);
    
    /* order pairs by elevation of target satellite (descending) */
    for (i=0;i<n;i++) {
        el[i]=rtk->ssat[(ix[sel[i]*2+1]-na)%MAXSAT].azel[1];
        ord[i]=i;
    }
    for (i=0;i<n-1;i++) for (j=i+1;j<n;j++) {
        if (el[ord[i]]<el[ord[j]]) {t=ord[i]; ord[i]=ord[j]; ord[j]=t;}
    }
    for (m=n-1;m>=mmin&&!stat;m--) {
        
        /* highest m pairs in original order */
        for (i=0;i<m;i++) idx[i]=ord[i];
        for (i=0;i<m-1;i++) for (j=i+1;j<m;j++) {
            if (idx[i]>idx[j]) {t=idx[i]; idx[i]=idx[j]; idx[j]=t;}
        }
        for (i=0;i<m;i++) {
            ys[i]=yb[idx[i]];
            for (j=0;j<m;j++) Qs[i+j*m]=Qn[idx[i]+idx[j]*n];
        }
        if (lambda(m,2,ys,Qs,bs,s)) continue;
        
        trace(3,"parnl_iflc: m=%d/%d ratio=%.2f thres=%.2f\n",m,n,
              s[0]>0.0?s[1]/s[0]:0.0,thres);
        
        if (s[0]>0.0&&s[1]/s[0]<thres) continue;
        if (nlsucc(m,Qs)<iflc_nlpsucc) continue;
        
        /* compact arrays to subset (idx ascending: in-place copy is safe) */
        for (i=0;i<m;i++) {
            k=idx[i];
            sel[i]=sel[k]; lam[i]=lam[k]; cw[i]=cw[k]; nw[i]=nw[k]; y[i]=y[k];
            b[i]=bs[i];
        }
        for (j=0;j<m;j++) for (i=0;i<m;i++) Qb[i+j*m]=Qb[idx[i]+idx[j]*n];
        for (j=0;j<m;j++) for (i=0;i<na;i++) Qab[i+j*na]=Qab[i+idx[j]*na];
        
        rtk->sol.ratio=s[0]>0?(float)(s[1]/s[0]):999.9f;
        if (rtk->sol.ratio>999.9) rtk->sol.ratio=999.9f;
        stat=m;
    }
    free(el); free(ord); free(idx); free(ys); free(Qs); free(bs);
    return stat;
}
/* MW wide-lane arc usable for WL fixing (min samples and arc length) --------*/
static int wlok(const ssat_t *ss, int minn)
{
    return ss->wln>=minn&&ss->wlf[0]>0.0&&ss->wlarc>=iflc_wlmint;
}
/* effective number of independent MW samples (time-correlated samples) ------*/
static double wlneff(const ssat_t *ss)
{
    double ne=iflc_wltau>0.0?1.0+ss->wlarc/iflc_wltau:ss->wln;
    return ne<ss->wln?ne:ss->wln;
}
/* start epoch of NL fix confirmation: clear counters if NL AR was not executed
* in the previous epoch (no base data, age of differential, float solution
* failed, ...), so that only consecutive epochs are counted ------------------*/
static void nlepoch(rtk_t *rtk)
{
    int i;
    if (!rtk->nlar) for (i=0;i<MAXSAT;i++) rtk->ssat[i].nlcnt=0;
    rtk->nlar=0;
}
/* confirmation count of fixed DD IF ambiguity af (m) of ref - tgt -----------
* the DD fixed in the previous epoch is re-expressed to the reference if the
* reference satellite has changed
* args   : int    ref,tgt   I   reference and target satellite
*          double af        I   fixed DD IF ambiguity (m)
*          int    *pc,*pr   I   counters and references of previous epoch
*          double *pa       I   fixed DD IF ambiguities of previous epoch (m)
* return : consecutive epochs with the same fix including the current one
*-----------------------------------------------------------------------------*/
static int nlcount(int ref, int tgt, double af, const int *pc, const int *pr,
                   const double *pa)
{
    int r=ref-1,t=tgt-1,cnt=0;
    double ap=0.0;
    
    if (pc[t]>0&&pr[t]==ref) { /* same reference */
        cnt=pc[t]; ap=pa[t];
    }
    else if (pc[r]>0&&pr[r]==tgt) { /* target was the reference */
        cnt=pc[r]; ap=-pa[r];
    }
    else if (pc[t]>0&&pc[r]>0&&pr[t]==pr[r]) { /* both to old reference */
        cnt=MIN(pc[t],pc[r]); ap=pa[t]-pa[r];
    }
    return cnt>0&&fabs(ap-af)<1E-4?cnt+1:1;
}
/* compact IFLC per-pair arrays and covariances to subset idx (ascending) ----*/
static void compact_iflc(int n, int m, const int *idx, int na, int *sel,
                         double *lam, double *cw, double *nw, double *y,
                         double *b, double *Qb, double *Qab)
{
    int i,j,k;
    for (i=0;i<m;i++) {
        k=idx[i];
        sel[i]=sel[k]; lam[i]=lam[k]; cw[i]=cw[k]; nw[i]=nw[k]; y[i]=y[k];
        b[i]=b[k];
    }
    for (j=0;j<m;j++) for (i=0;i<m;i++) Qb[i+j*m]=Qb[idx[i]+idx[j]*n];
    for (j=0;j<m;j++) for (i=0;i<na;i++) Qab[i+j*na]=Qab[i+idx[j]*na];
}
/* resolve iono-free ambiguity by wide-lane/narrow-lane decomposition ---------
* the iono-free (IF) phase-bias state of a DD pair (m) is decomposed as
*   A_IF = lam_NL*N1 + lam_NL*f2/(f1-f2)*N_WL,  lam_NL=c/(f1+f2)
* 1) N_WL: fixed by rounding the DD Melbourne-Wubbena wide-lane average
*          (thresholds: options pos2-iflcwlminn/wlmaxfrac/wlmaxsig/wlminstd;
*          std of the mean with effective samples 1+arc/pos2-iflcwltau, min
*          arc length pos2-iflcwlmint, arc: tracked time without data gaps)
* 2) N1  : narrow-lane float N1=A_IF/lam_NL-f2/(f1-f2)*N_WL, searched by
*          LAMBDA with Q(N1)=Q(A_IF)/lam_NL^2 and validated by ratio-test and
*          bootstrapped success rate with Q(N1) inflated by pos2-iflcnlqfact^2
*          (min pos2-iflcnlpsucc); min number of ambiguities: option
*          pos2-iflcnlminfix; a pair is used after the same fix for
*          pos2-iflcnlconfirm consecutive epochs (nlcount())
* 3) fixed A_IF=lam_NL*(N1+f2/(f1-f2)*N_WL) is used for the conditional
*    update of the float states and restored into xa
* if the ratio-test fails and partial AR is enabled, lower-elevation NL
* ambiguities are dropped (parnl_iflc()).
* GLONASS (FDMA) is excluded. return number of fixed DD ambiguities
*-----------------------------------------------------------------------------*/
static int resamb_iflc(rtk_t *rtk, double *bias, double *xa)
{
    prcopt_t *opt=&rtk->opt;
    ssat_t *si,*sj;
    double *y,*yb,*DP,*Qb,*Qn,*Qab,*QQ,*db,*b,*lam,*cw,*nw,s[2],f1,f2,dw,sw;
    int i,j,k,n,nb,info,nx=rtk->nx,na=rtk->na,*ix,*sel;
    int minn=iflc_wlminn<2?2:iflc_wlminn,nlmin=iflc_nlminfix<2?2:iflc_nlminfix;
    int pc[MAXSAT],pr[MAXSAT],hist[MAXSAT]={0};
    double pa[MAXSAT];
    
    trace(3,"resamb_iflc: nx=%d\n",nx);
    
    /* NL fix confirmation counters: kept only if fixed again this epoch */
    for (i=0;i<MAXSAT;i++) {
        pc[i]=rtk->ssat[i].nlcnt;
        pr[i]=rtk->ssat[i].nlref;
        pa[i]=rtk->ssat[i].nlafix;
        rtk->ssat[i].nlcnt=0;
        
        /* satellites (target and reference) with NL fix in previous epoch */
        if (pc[i]>0) hist[i]=hist[pr[i]-1]=1;
    }
    rtk->nlar=1;
    
    ix=imat(nx,2);
    if ((nb=ddidx(rtk,ix))<=0) {
        errmsg(rtk,"no valid double-difference\n");
        free(ix);
        return 0;
    }
    sel=imat(nb,1); lam=mat(nb,1); cw=mat(nb,1); nw=mat(nb,1);
    
    /* re-pair DD: ddidx() selects the reference without the WL state, so
       per reference group choose the highest-elevation member with a
       converged MW average as reference (a slipped reference would block
       the WL fix of the whole system). satellites with NL fix in the previous
       epoch are preferred to keep the confirmation counts of the group */
    for (k=0;k<nb;) {
        int ref=ix[k*2],g,g1,nm=0,best=-1,h,hb=0,mem[MAXSAT+1];
        double el,elb=-1.0;
        for (g1=k;g1<nb&&ix[g1*2]==ref;g1++) ;
        mem[nm++]=ref;
        for (g=k;g<g1&&nm<=MAXSAT;g++) mem[nm++]=ix[g*2+1];
        for (g=0;g<nm;g++) {
            si=rtk->ssat+(mem[g]-na)%MAXSAT;
            if (!wlok(si,minn)) continue;
            h=hist[(mem[g]-na)%MAXSAT];
            el=si->azel[1];
            if (h>hb||(h==hb&&el>elb)) {hb=h; elb=el; best=mem[g];}
        }
        if (best>=0&&best!=ref) {
            trace(3,"resamb_iflc: reference changed sat=%d->%d\n",
                  (ref-na)%MAXSAT+1,(best-na)%MAXSAT+1);
            for (g=0,i=k;g<nm&&i<g1;g++) {
                if (mem[g]==best) continue;
                ix[i*2]=best; ix[i*2+1]=mem[g]; i++;
            }
        }
        k=g1;
    }
    /* select DD pairs with fixed wide-lane */
    for (k=n=0;k<nb;k++) {
        si=rtk->ssat+(ix[k*2  ]-na)%MAXSAT;
        sj=rtk->ssat+(ix[k*2+1]-na)%MAXSAT;
        sj->fix[0]=1;
        if (si->sys==SYS_GLO||!wlok(si,minn)||!wlok(sj,minn)) continue;
        f1=si->wlf[0]; f2=si->wlf[1];
        if (f1<=f2||sj->wlf[0]!=f1||sj->wlf[1]!=f2) continue;
        
        dw=si->wlm-sj->wlm; /* DD wide-lane: ref - target as y=x[ref]-x[tgt] */
        /* std of DD mean with effective (independent) samples: MW samples are
           time-correlated by code multipath */
        sw=sqrt(MAXV(si->wlv/(si->wln-1),SQR(iflc_wlminstd))/wlneff(si)+
                MAXV(sj->wlv/(sj->wln-1),SQR(iflc_wlminstd))/wlneff(sj));
        if (fabs(dw-ROUND(dw))>iflc_wlmaxfrac||sw>iflc_wlmaxsig) {
            trace(3,"resamb_iflc: WL not fixed sat=%d-%d dw=%.3f sw=%.3f\n",
                  (ix[k*2]-na)%MAXSAT+1,(ix[k*2+1]-na)%MAXSAT+1,dw,sw);
            continue;
        }
        sel[n]=k;
        nw [n]=ROUND(dw);
        lam[n]=CLIGHT/(f1+f2);
        cw [n]=f2/(f1-f2);
        n++;
    }
    /* reference satellites keep fix=2 only if any target in their group */
    for (k=0;k<nb;k++) rtk->ssat[(ix[k*2]-na)%MAXSAT].fix[0]=1;
    
    if (n<nlmin) {
        trace(3,"resamb_iflc: too few WL fixed (n=%d nb=%d)\n",n,nb);
        free(ix); free(sel); free(lam); free(cw); free(nw);
        return 0;
    }
    y=mat(n,1); yb=mat(n,1); DP=mat(n,nx-na); Qb=mat(n,n); Qn=mat(n,n);
    Qab=mat(na,n); QQ=mat(na,n); db=mat(n,1); b=mat(n,2);
    
    /* DD IF ambiguity (m) and covariances, Qb=D*Qc*D', Qab=Qac*D' */
    for (i=0;i<n;i++) {
        k=sel[i];
        y[i]=rtk->x[ix[k*2]]-rtk->x[ix[k*2+1]];
    }
    for (j=0;j<nx-na;j++) for (i=0;i<n;i++) {
        k=sel[i];
        DP[i+j*n]=rtk->P[ix[k*2]+(na+j)*nx]-rtk->P[ix[k*2+1]+(na+j)*nx];
    }
    for (j=0;j<n;j++) for (i=0;i<n;i++) {
        k=sel[j];
        Qb[i+j*n]=DP[i+(ix[k*2]-na)*n]-DP[i+(ix[k*2+1]-na)*n];
        Qn[i+j*n]=Qb[i+j*n]/(lam[i]*lam[j]);
    }
    for (j=0;j<n;j++) for (i=0;i<na;i++) {
        k=sel[j];
        Qab[i+j*na]=rtk->P[i+ix[k*2]*nx]-rtk->P[i+ix[k*2+1]*nx];
    }
    /* narrow-lane float ambiguity N1 (cycle) */
    for (i=0;i<n;i++) yb[i]=y[i]/lam[i]-cw[i]*nw[i];
    
    rtk->sol.ratio=0.0;
    
    if ((info=lambda(n,2,yb,Qn,b,s))) {
        errmsg(rtk,"lambda error (info=%d)\n",info);
        n=0;
    }
    else {
        rtk->sol.ratio=s[0]>0?(float)(s[1]/s[0]):0.0f;
        if (rtk->sol.ratio>999.9) rtk->sol.ratio=999.9f;
        
        double ps=nlsucc(n,Qn);
        if ((s[0]>0.0&&s[1]/s[0]<opt->thresar[0])||ps<iflc_nlpsucc) {
            extern int partial_ar;
            trace(3,"resamb_iflc: NL validation failed n=%d ratio=%.2f ps=%.6f\n",
                  n,rtk->sol.ratio,ps);
            
            /* partial AR: subset of higher-elevation NL ambiguities */
            n=partial_ar?parnl_iflc(rtk,n,ix,sel,lam,cw,nw,y,yb,Qn,Qb,Qab,b):0;
        }
    }
    /* NL fix confirmation: use only pairs whose fixed DD IF ambiguity is
       unchanged for iflc_nlconfirm consecutive epochs */
    if (n>0&&iflc_nlconfirm>1) {
        int *idx=imat(n,1),m=0,r,tg,cnt;
        double af;
        for (i=0;i<n;i++) {
            r =(ix[sel[i]*2  ]-na)%MAXSAT+1;
            tg=(ix[sel[i]*2+1]-na)%MAXSAT+1;
            sj=rtk->ssat+tg-1;
            af=lam[i]*(b[i]+cw[i]*nw[i]);
            cnt=nlcount(r,tg,af,pc,pr,pa);
            sj->nlafix=af; sj->nlref=r; sj->nlcnt=cnt;
            if (cnt>=iflc_nlconfirm) idx[m++]=i;
        }
        trace(3,"resamb_iflc: NL confirmed %d/%d\n",m,n);
        if (m<nlmin) n=0;
        else if (m<n) {
            compact_iflc(n,m,idx,na,sel,lam,cw,nw,y,b,Qb,Qab);
            n=m;
        }
        free(idx);
    }
    if (n>0) {
        /* fixed DD IF ambiguity (m): A=lam_NL*(N1+cw*N_WL) */
        for (i=0;i<n;i++) {
            bias[i]=lam[i]*(b[i]+cw[i]*nw[i]);
            y[i]-=bias[i];
        }
        for (i=0;i<na;i++) {
            rtk->xa[i]=rtk->x[i];
            for (j=0;j<na;j++) rtk->Pa[i+j*na]=rtk->P[i+j*nx];
        }
        if (!matinv(Qb,n)) {
            /* xa=xa-Qab*Qb^-1*(y-A), Pa=Pa-Qab*Qb^-1*Qab' */
            matmul("NN",n ,1,n, 1.0,Qb ,y ,0.0,db);
            matmul("NN",na,1,n,-1.0,Qab,db,1.0,rtk->xa);
            matmul("NN",na,n,n, 1.0,Qab,Qb,0.0,QQ);
            matmul("NT",na,na,n,-1.0,QQ,Qab,1.0,rtk->Pa);
            
            /* restore SD IF ambiguity: x[tgt]=x[ref]-A for fixed pairs */
            for (i=0;i<nx;i++) xa[i]=rtk->x[i];
            for (i=0;i<na;i++) xa[i]=rtk->xa[i];
            for (i=0;i<n;i++) {
                k=sel[i];
                xa[ix[k*2+1]]=rtk->x[ix[k*2]]-bias[i];
                rtk->ssat[(ix[k*2  ]-na)%MAXSAT].fix[0]=2;
                rtk->ssat[(ix[k*2+1]-na)%MAXSAT].fix[0]=2;
            }
            trace(3,"resamb_iflc: validation ok (nb=%d n=%d ratio=%.2f)\n",nb,n,
                  rtk->sol.ratio);
        }
        else n=0;
    }
    free(ix); free(sel); free(lam); free(cw); free(nw);
    free(y); free(yb); free(DP); free(Qb); free(Qn); free(Qab); free(QQ);
    free(db); free(b);
    return n;
}
/* resolve integer ambiguity by LAMBDA ---------------------------------------*/
/* xh: ambiguities for fix-and-hold, used if *hold==2 (BIE: best integer
   candidate instead of the non-integer BIE average); *hold==1: hold xa */
static int resamb_LAMBDA(rtk_t *rtk, double *bias, double *xa, double *xh,
                         int *hold)
{
    prcopt_t *opt=&rtk->opt;
    int i,j,nb,info,nx=rtk->nx,na=rtk->na;
    double *DP,*y,*b,*db,*Qb,*Qab,*QQ,s[2];
    int *ix;

    trace(3,"resamb_LAMBDA : nx=%d\n",nx);
    
    rtk->sol.ratio=0.0;
    
    if (rtk->opt.mode<=PMODE_DGPS||rtk->opt.modear==ARMODE_OFF||
        rtk->opt.thresar[0]<1.0) {
        return 0;
    }
    if (rtk->opt.modear==ARMODE_WLNL||rtk->opt.modear==ARMODE_TCAR) {
        return resamb_multistep(rtk,bias,xa);
    }
    /* iono-free: IF ambiguity is not integer, use WL/NL decomposition */
    if (rtk->opt.ionoopt==IONOOPT_IFLC) {
        return resamb_iflc(rtk,bias,xa);
    }
    /* index of SD to DD transformation matrix D */
    ix=imat(nx,2);
    if ((nb=ddidx(rtk,ix))<=0) {
        errmsg(rtk,"no valid double-difference\n");
        free(ix);
        return 0;
    }
    y=mat(nb,1); DP=mat(nb,nx-na); b=mat(nb,2); db=mat(nb,1); Qb=mat(nb,nb);
    Qab=mat(na,nb); QQ=mat(na,nb);
    
    /* y=D*xc, Qb=D*Qc*D', Qab=Qac*D' */
    for (i=0;i<nb;i++) {
        y[i]=rtk->x[ix[i*2]]-rtk->x[ix[i*2+1]];
    }
    for (j=0;j<nx-na;j++) for (i=0;i<nb;i++) {
        DP[i+j*nb]=rtk->P[ix[i*2]+(na+j)*nx]-rtk->P[ix[i*2+1]+(na+j)*nx];
    }
    for (j=0;j<nb;j++) for (i=0;i<nb;i++) {
        Qb[i+j*nb]=DP[i+(ix[j*2]-na)*nb]-DP[i+(ix[j*2+1]-na)*nb];
    }
    for (j=0;j<nb;j++) for (i=0;i<na;i++) {
        Qab[i+j*na]=rtk->P[i+ix[j*2]*nx]-rtk->P[i+ix[j*2+1]*nx];
    }
    /* best integer equivariant (BIE) estimation ------------------------------
     * average the BIE_NCAND best integer candidates from the LAMBDA search,
     * weighted by their likelihood exp(-0.5*s) (s = squared norm from the
     * search), giving the minimum mean-squared-error ambiguity estimator
     * (Teunissen, 1999) instead of hard-fixing to the single best ILS
     * candidate. unlike ILS there is no accept/reject ratio test - the
     * weighted combination is always used as the "fixed" solution. */
    if (bie_ar) {
        int m=nb+1<BIE_NCAND?nb+1:BIE_NCAND;
        double *bm,*sm,*w,*bias_bie,smin,wsum;
        int info_bie,fallthru=0;

        if (m<2) m=2;
        bm=mat(nb,m); sm=mat(m,1); w=mat(m,1); bias_bie=mat(nb,1);

        if (!(info_bie=lambda(nb,m,y,Qb,bm,sm))) {
            smin=sm[0]; wsum=0.0;
            for (j=0;j<m;j++) wsum+=(w[j]=exp(-0.5*(sm[j]-smin)));
            for (j=0;j<m;j++) w[j]/=wsum;
            for (i=0;i<nb;i++) {
                bias_bie[i]=0.0;
                for (j=0;j<m;j++) bias_bie[i]+=w[j]*bm[i+j*nb];
            }
            rtk->sol.ratio=sm[0]>0?(float)(sm[1]/sm[0]):0.0f;
            if (rtk->sol.ratio>999.9) rtk->sol.ratio=999.9f;

            /* validation by ratio-test (same as ILS): without it every epoch
               with nb>1 would be reported as fixed */
            if (sm[0]>0.0&&sm[1]/sm[0]<opt->thresar[0]) {
                trace(3,"resamb_LAMBDA(BIE): validation failed ratio=%.2f\n",
                      rtk->sol.ratio);
                
                /* fall through to ILS search with partial AR */
                if (partial_ar) fallthru=1; else nb=0;
            }
            else {
                printf("BIE AR: count=%d, ncand=%d, ratio=%.2f - APPLIED\n",
                       nb,m,rtk->sol.ratio);

                for (i=0;i<na;i++) {
                    rtk->xa[i]=rtk->x[i];
                    for (j=0;j<na;j++) rtk->Pa[i+j*na]=rtk->P[i+j*nx];
                }
                for (i=0;i<nb;i++) {
                    bias[i]=bias_bie[i];
                    y[i]-=bias_bie[i];
                }
                if (!matinv(Qb,nb)) {
                    matmul("NN",nb,1,nb, 1.0,Qb ,y,0.0,db);
                    matmul("NN",na,1,nb,-1.0,Qab,db,1.0,rtk->xa);

                    /* covariance of BIE solution (Qa=Qa-Qab*Qb^-1*Qab') */
                    matmul("NN",na,nb,nb, 1.0,Qab,Qb ,0.0,QQ);
                    matmul("NT",na,na,nb,-1.0,QQ ,Qab,1.0,rtk->Pa);

                    trace(3,"resamb_LAMBDA(BIE): nb=%d ncand=%d ratio=%.2f\n",
                          nb,m,rtk->sol.ratio);

                    restamb(rtk,bias,nb,xa);
                    
                    /* hold: best integer candidate (validated by ratio-test) */
                    restamb(rtk,bm,nb,xh);
                    *hold=2;
                }
                else nb=0;
            }
        }
        else {
            errmsg(rtk,"BIE lambda search failed (info=%d)\n",info_bie);
            nb=0;
        }
        free(bm); free(sm); free(w); free(bias_bie);

        if (!fallthru) {
            free(ix);
            free(y); free(DP); free(b); free(db); free(Qb); free(Qab); free(QQ);
            return nb;
        }
        trace(3,"resamb_LAMBDA: BIE validation failed, trying ILS/partial AR\n");
    }
    /* LAMBDA/MLAMBDA ILS (integer least-square) estimation */
    if (!(info=lambda(nb,2,y,Qb,b,s))) {
        double ratio = s[0]>0 ? s[1]/s[0] : 999.9;
        printf("Standard AR: count=%d, ratio=%.2f (threshold=%.2f)%s\n", 
               nb, ratio, opt->thresar[0], ratio >= opt->thresar[0] ? " - FIXED" : "");
        trace(4,"N(1)="); tracemat(4,b   ,1,nb,10,3);
        trace(4,"N(2)="); tracemat(4,b+nb,1,nb,10,3);
        
        rtk->sol.ratio=s[0]>0?(float)(s[1]/s[0]):0.0f;
        if (rtk->sol.ratio>999.9) rtk->sol.ratio=999.9f;
        
        /* validation by popular ratio-test */
        if (s[0]<=0.0||s[1]/s[0]>=opt->thresar[0]) {
            
            /* transform float to fixed solution (xa=xa-Qab*Qb\(b0-b)) */
            for (i=0;i<na;i++) {
                rtk->xa[i]=rtk->x[i];
                for (j=0;j<na;j++) rtk->Pa[i+j*na]=rtk->P[i+j*nx];
            }
            for (i=0;i<nb;i++) {
                bias[i]=b[i];
                y[i]-=b[i];
            }
            if (!matinv(Qb,nb)) {
                matmul("NN",nb,1,nb, 1.0,Qb ,y,0.0,db);
                matmul("NN",na,1,nb,-1.0,Qab,db,1.0,rtk->xa);
                
                /* covariance of fixed solution (Qa=Qa-Qab*Qb^-1*Qab') */
                matmul("NN",na,nb,nb, 1.0,Qab,Qb ,0.0,QQ);
                matmul("NT",na,na,nb,-1.0,QQ ,Qab,1.0,rtk->Pa);
                
                trace(3,"resamb : validation ok (nb=%d ratio=%.2f s=%.2f/%.2f)\n",
                      nb,s[0]==0.0?0.0:s[1]/s[0],s[0],s[1]);
                
                /* restore SD ambiguity */
                restamb(rtk,bias,nb,xa);
            }
            else nb=0;
        }
        else { /* validation failed */
            extern int partial_ar;
            int nf=NF(opt);
            if (partial_ar) {
                int k, r, c, info_sub, stat_sub=0;
                int *sort_idx = imat(nb, 1);
                double *el = mat(nb, 1);
                
                trace(3, "resamb_LAMBDA: validation failed (ratio=%.2f), trying Partial AR...\n", s[1]/s[0]);
                
                for (i=0;i<nb;i++) {
                    int sat = (ix[i*2+1] - na) % MAXSAT + 1;
                    el[i] = (sat > 0 && sat <= MAXSAT) ? rtk->ssat[sat-1].azel[1] : 0.0;
                    sort_idx[i] = i;
                }
                
                for (r=0;r<nb-1;r++) {
                    for (c=r+1;c<nb;c++) {
                        if (el[sort_idx[r]] < el[sort_idx[c]]) {
                            int tmp = sort_idx[r];
                            sort_idx[r] = sort_idx[c];
                            sort_idx[c] = tmp;
                        }
                    }
                }
                
                /* min subset size (opt->minfix is the hold count, not a size) */
                int min_k = par_minamb < 2 ? 2 : par_minamb;
                
                for (k=nb-1; k>=min_k; k--) {
                    double *y_sub = mat(k, 1);
                    double *Q_sub = mat(k, k);
                    double *b_sub = mat(k, 2);
                    double s_sub[2];
                    int *sub_idx = imat(k, 1);
                    
                    /* Copy first k elements of sort_idx and sort them ascending to preserve original order */
                    for (r=0; r<k; r++) sub_idx[r] = sort_idx[r];
                    for (r=0; r<k-1; r++) {
                        for (c=r+1; c<k; c++) {
                            if (sub_idx[r] > sub_idx[c]) {
                                int tmp = sub_idx[r];
                                sub_idx[r] = sub_idx[c];
                                sub_idx[c] = tmp;
                            }
                        }
                    }
                    
                    for (r=0; r<k; r++) {
                        y_sub[r] = y[sub_idx[r]];
                        for (c=0; c<k; c++) {
                            Q_sub[r + c * k] = Qb[sub_idx[r] + sub_idx[c] * nb];
                        }
                    }
                    
                    for (r=0; r<k; r++) Q_sub[r+r*k] += 1e-4;
                    
                    if (!(info_sub = lambda(k, 2, y_sub, Q_sub, b_sub, s_sub))) {
                        double ratio_sub = s_sub[0]>0 ? s_sub[1]/s_sub[0] : 999.9;
                        double par_threshold = opt->thresar[0] * 1.5;
                        if (par_threshold < 3.5) par_threshold = 3.5;
                        printf("  Partial AR Standard: subset_size=%d, ratio=%.2f (threshold=%.2f)%s\n",
                               k, ratio_sub, par_threshold, ratio_sub >= par_threshold ? " - FIXED" : "");
                        if (s_sub[0]<=0.0||s_sub[1]/s_sub[0]>=par_threshold) {
                            trace(3, "Partial AR: validation ok for subset size %d (ratio=%.2f)\n", k, s_sub[1]/s_sub[0]);
                            
                            double *Qab_sub = mat(na, k);
                            double *db_sub = mat(k, 1);
                            double *QQ_sub = mat(na, k);
                            
                            for (r=0; r<na; r++) {
                                for (c=0; c<k; c++) {
                                    Qab_sub[r + c * na] = Qab[r + sub_idx[c] * na];
                                }
                            }
                            
                            for (r=0; r<na; r++) {
                                rtk->xa[r] = rtk->x[r];
                                for (c=0; c<na; c++) rtk->Pa[r + c * na] = rtk->P[r + c * nx];
                            }
                            
                            for (r=0; r<k; r++) {
                                bias[r] = b_sub[r];
                                y_sub[r] -= b_sub[r];
                            }
                            
                            if (!matinv(Q_sub, k)) {
                                matmul("NN", k, 1, k, 1.0, Q_sub, y_sub, 0.0, db_sub);
                                matmul("NN", na, 1, k,-1.0, Qab_sub, db_sub, 1.0, rtk->xa);
                                
                                matmul("NN", na, k, k, 1.0, Qab_sub, Q_sub, 0.0, QQ_sub);
                                matmul("NT", na, na, k,-1.0, QQ_sub, Qab_sub, 1.0, rtk->Pa);
                                /* force symmetry and positive-definiteness of Pa */
                                for (r=0; r<na; r++) {
                                    for (c=0; c<r; c++) {
                                        double val = 0.5 * (rtk->Pa[r + c*na] + rtk->Pa[c + r*na]);
                                        rtk->Pa[r + c*na] = rtk->Pa[c + r*na] = val;
                                    }
                                }
                                for (r=0; r<na; r++) {
                                    rtk->Pa[r + r*na] += 1e-6;
                                    if (rtk->Pa[r + r*na] < 1e-6) rtk->Pa[r + r*na] = 1e-6;
                                }
                                
                                /* Update SSAT fix flags: set all to 1 (float) first */
                                for (r=0; r<MAXSAT; r++) for (c=0; c<nf; c++) {
                                    rtk->ssat[r].fix[c] = 1;
                                }
                                /* Mark resolved subset elements as fixed */
                                for (r=0; r<k; r++) {
                                    int ref_sat = (ix[sub_idx[r]*2] - na) % MAXSAT + 1;
                                    int tar_sat = (ix[sub_idx[r]*2+1] - na) % MAXSAT + 1;
                                    int f = (ix[sub_idx[r]*2+1] - na) / MAXSAT;
                                    rtk->ssat[ref_sat-1].fix[f] = 2;
                                    rtk->ssat[tar_sat-1].fix[f] = 2;
                                }
                                
                                restamb(rtk, bias, k, xa);
                                
                                rtk->sol.ratio = s_sub[0]>0 ? (float)(s_sub[1]/s_sub[0]) : 0.0f;
                                if (rtk->sol.ratio>999.9) rtk->sol.ratio = 999.9f;
                                
                                stat_sub = k;
                            }
                            
                            free(Qab_sub); free(db_sub); free(QQ_sub);
                        }
                    }
                    
                    free(y_sub); free(Q_sub); free(b_sub);
                    free(sub_idx);
                    
                    if (stat_sub > 0) break;
                }
                
                free(sort_idx); free(el);
                if (stat_sub > 0) {
                    nb = stat_sub;
                } else {
                    errmsg(rtk,"ambiguity validation failed (nb=%d ratio=%.2f s=%.2f/%.2f)\n",
                           nb,s[1]/s[0],s[0],s[1]);
                    nb=0;
                }
            } else {
                errmsg(rtk,"ambiguity validation failed (nb=%d ratio=%.2f s=%.2f/%.2f)\n",
                       nb,s[1]/s[0],s[0],s[1]);
                nb=0;
            }
        }
    }
    else {
        printf("Standard AR: count=%d, ratio=failed (info=%d)\n", nb, info);
        errmsg(rtk,"lambda error (info=%d)\n",info);
        nb=0;
    }
    free(ix);
    free(y); free(DP); free(b); free(db); free(Qb); free(Qab); free(QQ);
    
    return nb; /* number of ambiguities */
}
/* validation of solution ----------------------------------------------------*/
static int valpos(rtk_t *rtk, const double *v, const double *R, const int *vflg,
                  int nv, double thres)
{
    double fact=thres*thres;
    int i,stat=1,sat1,sat2,type,freq;
    char *stype;
    
    trace(3,"valpos  : nv=%d thres=%.1f\n",nv,thres);
    
    /* post-fit residual test */
    for (i=0;i<nv;i++) {
        if (v[i]*v[i]<=fact*R[i+i*nv]) continue;
        sat1=(vflg[i]>>16)&0xFF;
        sat2=(vflg[i]>> 8)&0xFF;
        type=(vflg[i]>> 4)&0xF;
        freq=vflg[i]&0xF;
        stype=type==0?"L":(type==1?"L":"C");
        errmsg(rtk,"large residual (sat=%2d-%2d %s%d v=%6.3f sig=%.3f)\n",
              sat1,sat2,stype,freq+1,v[i],SQRT(R[i+i*nv]));
    }
    return stat;
}
/* relative positioning ------------------------------------------------------*/
static int relpos(rtk_t *rtk, const obsd_t *obs, int nu, int nr,
                  const nav_t *nav)
{
    prcopt_t *opt=&rtk->opt;
    gtime_t time=obs[0].time;
    double *rs,*dts,*var,*y,*e,*azel,*freq,*v,*H,*R,*xp,*Pp,*xa,*xh,*bias,dt;
    int i,j,f,n=nu+nr,ns,ny,nv,sat[MAXSAT],iu[MAXSAT],ir[MAXSAT],niter,hold=1;
    int info,vflg[MAXOBS*NFREQ*2+1],svh[MAXOBS*2];
    int stat=rtk->opt.mode<=PMODE_DGPS?SOLQ_DGPS:SOLQ_FLOAT;
    int nf=opt->ionoopt==IONOOPT_IFLC?1:opt->nf;
    
    trace(3,"relpos  : nx=%d nu=%d nr=%d\n",rtk->nx,nu,nr);
    
    dt=timediff(time,obs[nu].time);
    
    rs=mat(6,n); dts=mat(2,n); var=mat(1,n); y=mat(nf*2,n); e=mat(3,n);
    azel=zeros(2,n); freq=zeros(nf,n);
    
    for (i=0;i<MAXSAT;i++) {
        rtk->ssat[i].sys=satsys(i+1,NULL);
        for (j=0;j<NFREQ;j++) rtk->ssat[i].vsat[j]=0;
        for (j=1;j<NFREQ;j++) rtk->ssat[i].snr [j]=0;
    }
    /* satellite positions/clocks */
    satposs(time,obs,n,nav,opt->sateph,rs,dts,var,svh);
    
    /* UD (undifferenced) residuals for base station */
    if (!zdres(1,obs+nu,nr,rs+nu*6,dts+nu*2,var+nu,svh+nu,nav,rtk->rb,opt,1,
               y+nu*nf*2,e+nu*3,azel+nu*2,freq+nu*nf)) {
        errmsg(rtk,"initial base station position error\n");
        
        free(rs); free(dts); free(var); free(y); free(e); free(azel);
        free(freq);
        return 0;
    }
    /* time-interpolation of residuals (for post-processing) */
    if (opt->intpref) {
        dt=intpres(time,obs+nu,nr,nav,rtk,y+nu*nf*2);
    }
    /* select common satellites between rover and base-station */
    if ((ns=selsat(obs,azel,nu,nr,opt,sat,iu,ir))<=0) {
        errmsg(rtk,"no common satellite\n");
        
        free(rs); free(dts); free(var); free(y); free(e); free(azel);
        free(freq);
        return 0;
    }
    /* temporal update of states */
    udstate(rtk,obs,sat,iu,ir,ns,nav);
    
    trace(4,"x(0)="); tracemat(4,rtk->x,1,NR(opt),13,4);
    
    xp=mat(rtk->nx,1); Pp=zeros(rtk->nx,rtk->nx); xa=mat(rtk->nx,1);
    xh=mat(rtk->nx,1);
    matcpy(xp,rtk->x,rtk->nx,1);
    
    ny=ns*nf*2+2;
    v=mat(ny,1); H=zeros(rtk->nx,ny); R=mat(ny,ny); bias=mat(rtk->nx,1);
    
    /* add 2 iterations for baseline-constraint moving-base */
    niter=opt->niter+(opt->mode==PMODE_MOVEB&&opt->baseline[0]>0.0?2:0);
    
    for (i=0;i<niter;i++) {
        /* UD (undifferenced) residuals for rover */
        if (!zdres(0,obs,nu,rs,dts,var,svh,nav,xp,opt,0,y,e,azel,freq)) {
            errmsg(rtk,"rover initial position error\n");
            stat=SOLQ_NONE;
            break;
        }
        /* DD (double-differenced) residuals and partial derivatives */
        if ((nv=ddres(rtk,nav,dt,xp,Pp,sat,y,e,azel,freq,iu,ir,ns,v,H,R,
                      vflg))<1) {
            errmsg(rtk,"no double-differenced residual\n");
            stat=SOLQ_NONE;
            break;
        }
        /* Kalman filter measurement update */
        matcpy(Pp,rtk->P,rtk->nx,rtk->nx);
        if ((info=filter(xp,Pp,H,v,R,rtk->nx,nv))) {
            errmsg(rtk,"filter error (info=%d)\n",info);
            stat=SOLQ_NONE;
            break;
        }
        trace(4,"x(%d)=",i+1); tracemat(4,xp,1,NR(opt),13,4);
    }
    if (stat!=SOLQ_NONE&&zdres(0,obs,nu,rs,dts,var,svh,nav,xp,opt,0,y,e,azel,
                               freq)) {
        
        /* post-fit residuals for float solution */
        nv=ddres(rtk,nav,dt,xp,Pp,sat,y,e,azel,freq,iu,ir,ns,v,NULL,R,vflg);
        
        /* validation of float solution */
        if (valpos(rtk,v,R,vflg,nv,4.0)) {
            
            /* update state and covariance matrix */
            matcpy(rtk->x,xp,rtk->nx,1);
            matcpy(rtk->P,Pp,rtk->nx,rtk->nx);
            
            /* update ambiguity control struct */
            rtk->sol.ns=0;
            for (i=0;i<ns;i++) for (f=0;f<nf;f++) {
                if (!rtk->ssat[sat[i]-1].vsat[f]) continue;
                rtk->ssat[sat[i]-1].lock[f]++;
                rtk->ssat[sat[i]-1].outc[f]=0;
                if (f==0) rtk->sol.ns++; /* valid satellite count by L1 */
            }
            /* lack of valid satellites */
            if (rtk->sol.ns<4) stat=SOLQ_NONE;
        }
        else stat=SOLQ_NONE;
    }
    /* resolve integer ambiguity by LAMBDA */
    if (stat!=SOLQ_NONE&&resamb_LAMBDA(rtk,bias,xa,xh,&hold)>1) {
        
        if (zdres(0,obs,nu,rs,dts,var,svh,nav,xa,opt,0,y,e,azel,freq)) {
            
            /* post-fit reisiduals for fixed solution */
            nv=ddres(rtk,nav,dt,xa,NULL,sat,y,e,azel,freq,iu,ir,ns,v,NULL,R,
                     vflg);
            
            /* validation of fixed solution */
            if (valpos(rtk,v,R,vflg,nv,4.0)) {
                
                /* hold integer ambiguity */
                /* hold integer ambiguities (BIE: best integer candidate,
                   not the non-integer BIE average) */
                if (++rtk->nfix>=rtk->opt.minfix&&
                    rtk->opt.modear==ARMODE_FIXHOLD&&hold) {
                    holdamb(rtk,hold==2?xh:xa);
                }
                stat=SOLQ_FIX;
            }
        }
    }
    /* save solution status */
    if (stat==SOLQ_FIX) {
        for (i=0;i<3;i++) {
            rtk->sol.rr[i]=rtk->xa[i];
            rtk->sol.qr[i]=(float)rtk->Pa[i+i*rtk->na];
        }
        rtk->sol.qr[3]=(float)rtk->Pa[1];
        rtk->sol.qr[4]=(float)rtk->Pa[1+2*rtk->na];
        rtk->sol.qr[5]=(float)rtk->Pa[2];
        
        if (rtk->opt.dynamics) { /* velocity and covariance */
            for (i=3;i<6;i++) {
                rtk->sol.rr[i]=rtk->xa[i];
                rtk->sol.qv[i-3]=(float)rtk->Pa[i+i*rtk->na];
            }
            rtk->sol.qv[3]=(float)rtk->Pa[4+3*rtk->na];
            rtk->sol.qv[4]=(float)rtk->Pa[5+4*rtk->na];
            rtk->sol.qv[5]=(float)rtk->Pa[5+3*rtk->na];
        }
    }
    else {
        for (i=0;i<3;i++) {
            rtk->sol.rr[i]=rtk->x[i];
            rtk->sol.qr[i]=(float)rtk->P[i+i*rtk->nx];
        }
        rtk->sol.qr[3]=(float)rtk->P[1];
        rtk->sol.qr[4]=(float)rtk->P[1+2*rtk->nx];
        rtk->sol.qr[5]=(float)rtk->P[2];
        
        if (rtk->opt.dynamics) { /* velocity and covariance */
            for (i=3;i<6;i++) {
                rtk->sol.rr[i]=rtk->x[i];
                rtk->sol.qv[i-3]=(float)rtk->P[i+i*rtk->nx];
            }
            rtk->sol.qv[3]=(float)rtk->P[4+3*rtk->nx];
            rtk->sol.qv[4]=(float)rtk->P[5+4*rtk->nx];
            rtk->sol.qv[5]=(float)rtk->P[5+3*rtk->nx];
        }
        rtk->nfix=0;
    }
    for (i=0;i<n;i++) for (j=0;j<nf;j++) {
        int p=selfreqidx(obs+i,opt->nf,j,opt->freqopt);
        if (p<0||obs[i].L[p]==0.0) continue;
        rtk->ssat[obs[i].sat-1].pt[obs[i].rcv-1][j]=obs[i].time;
        rtk->ssat[obs[i].sat-1].ph[obs[i].rcv-1][j]=obs[i].L[p];
    }
    for (i=0;i<ns;i++) for (j=0;j<nf;j++) {
        int p=selfreqidx(obs+iu[i],opt->nf,j,opt->freqopt);
        
        /* output snr of rover receiver */
        if (p>=0) rtk->ssat[sat[i]-1].snr[j]=obs[iu[i]].SNR[p];
    }
    for (i=0;i<MAXSAT;i++) for (j=0;j<nf;j++) {
        if (rtk->ssat[i].fix[j]==2&&stat!=SOLQ_FIX) rtk->ssat[i].fix[j]=1;
        if (rtk->ssat[i].slip[j]&1) rtk->ssat[i].slipc[j]++;
    }
    free(rs); free(dts); free(var); free(y); free(e); free(azel); free(freq);
    free(xp); free(Pp);  free(xa); free(xh); free(v); free(H); free(R); free(bias);
    
    if (stat!=SOLQ_NONE) rtk->sol.stat=stat;
    
    return stat!=SOLQ_NONE;
}
/* initialize RTK control ------------------------------------------------------
* initialize RTK control struct
* args   : rtk_t    *rtk    IO  TKk control/result struct
*          prcopt_t *opt    I   positioning options (see rtklib.h)
* return : none
*-----------------------------------------------------------------------------*/
extern void rtkinit(rtk_t *rtk, const prcopt_t *opt)
{
    sol_t sol0={{0}};
    ambc_t ambc0={{{0}}};
    ssat_t ssat0={0};
    int i;
    
    trace(3,"rtkinit :\n");
    
    rtk->sol=sol0;
    for (i=0;i<6;i++) rtk->rb[i]=0.0;
    rtk->nx=opt->mode<=PMODE_FIXED?NX(opt):pppnx(opt);
    rtk->na=opt->mode<=PMODE_FIXED?NR(opt):pppnx(opt);
    rtk->tt=0.0;
    rtk->x=zeros(rtk->nx,1);
    rtk->P=zeros(rtk->nx,rtk->nx);
    rtk->xa=zeros(rtk->na,1);
    rtk->Pa=zeros(rtk->na,rtk->na);
    rtk->nfix=rtk->neb=0;
    rtk->nlar=0;
    for (i=0;i<MAXSAT;i++) {
        rtk->ambc[i]=ambc0;
        rtk->ssat[i]=ssat0;
    }
    for (i=0;i<MAXERRMSG;i++) rtk->errbuf[i]=0;
    rtk->opt=*opt;
}
/* free rtk control ------------------------------------------------------------
* free memory for rtk control struct
* args   : rtk_t    *rtk    IO  rtk control/result struct
* return : none
*-----------------------------------------------------------------------------*/
extern void rtkfree(rtk_t *rtk)
{
    trace(3,"rtkfree :\n");
    
    rtk->nx=rtk->na=0;
    free(rtk->x ); rtk->x =NULL;
    free(rtk->P ); rtk->P =NULL;
    free(rtk->xa); rtk->xa=NULL;
    free(rtk->Pa); rtk->Pa=NULL;
}
/* precise positioning ---------------------------------------------------------
* input observation data and navigation message, compute rover position by 
* precise positioning
* args   : rtk_t *rtk       IO  RTK control/result struct
*            rtk->sol       IO  solution
*                .time      O   solution time
*                .rr[]      IO  rover position/velocity
*                               (I:fixed mode,O:single mode)
*                .dtr[0]    O   receiver clock bias (s)
*                .dtr[1-5]  O   receiver GLO/GAL/BDS/IRN/QZS-GPS time offset (s)
*                .Qr[]      O   rover position covarinace
*                .stat      O   solution status (SOLQ_???)
*                .ns        O   number of valid satellites
*                .age       O   age of differential (s)
*                .ratio     O   ratio factor for ambiguity validation
*            rtk->rb[]      IO  base station position/velocity
*                               (I:relative mode,O:moving-base mode)
*            rtk->nx        I   number of all states
*            rtk->na        I   number of integer states
*            rtk->ns        O   number of valid satellites in use
*            rtk->tt        O   time difference between current and previous (s)
*            rtk->x[]       IO  float states pre-filter and post-filter
*            rtk->P[]       IO  float covariance pre-filter and post-filter
*            rtk->xa[]      O   fixed states after AR
*            rtk->Pa[]      O   fixed covariance after AR
*            rtk->ssat[s]   IO  satellite {s+1} status
*                .sys       O   system (SYS_???)
*                .az   [r]  O   azimuth angle   (rad) (r=0:rover,1:base)
*                .el   [r]  O   elevation angle (rad) (r=0:rover,1:base)
*                .vs   [r]  O   data valid single     (r=0:rover,1:base)
*                .resp [f]  O   freq(f+1) pseudorange residual (m)
*                .resc [f]  O   freq(f+1) carrier-phase residual (m)
*                .vsat [f]  O   freq(f+1) data vaild (0:invalid,1:valid)
*                .fix  [f]  O   freq(f+1) ambiguity flag
*                               (0:nodata,1:float,2:fix,3:hold)
*                .slip [f]  O   freq(f+1) cycle slip flag
*                               (bit8-7:rcv1 LLI, bit6-5:rcv2 LLI,
*                                bit2:parity unknown, bit1:slip)
*                .lock [f]  IO  freq(f+1) carrier lock count
*                .outc [f]  IO  freq(f+1) carrier outage count
*                .slipc[f]  IO  freq(f+1) cycle slip count
*                .rejc [f]  IO  freq(f+1) data reject count
*                .gf        IO  geometry-free phase (L1-L2) (m)
*                .gf2       IO  geometry-free phase (L1-L5) (m)
*            rtk->nfix      IO  number of continuous fixes of ambiguity
*            rtk->neb       IO  bytes of error message buffer
*            rtk->errbuf    IO  error message buffer
*            rtk->tstr      O   time string for debug
*            rtk->opt       I   processing options
*          obsd_t *obs      I   observation data for an epoch
*                               obs[i].rcv=1:rover,2:reference
*                               sorted by receiver and satellte
*          int    n         I   number of observation data
*          nav_t  *nav      I   navigation messages
* return : status (0:no solution,1:valid solution)
* notes  : before calling function, base station position rtk->sol.rb[] should
*          be properly set for relative mode except for moving-baseline
*-----------------------------------------------------------------------------*/
extern int rtkpos(rtk_t *rtk, const obsd_t *obs, int n, const nav_t *nav)
{
    prcopt_t *opt=&rtk->opt;
    sol_t solb={{0}};
    gtime_t time;
    int i,nu,nr;
    char msg[128]="";
    
    trace(3,"rtkpos  : time=%s n=%d\n",time_str(obs[0].time,3),n);
    trace(4,"obs=\n"); traceobs(4,obs,n);
    
    nlepoch(rtk); /* start epoch of IFLC NL fix confirmation */
    
    /* set base staion position */
    if (opt->refpos<=POSOPT_RINEX&&opt->mode!=PMODE_SINGLE&&
        opt->mode!=PMODE_MOVEB) {
        for (i=0;i<6;i++) rtk->rb[i]=i<3?opt->rb[i]:0.0;
    }
    /* count rover/base station observations */
    for (nu=0;nu   <n&&obs[nu   ].rcv==1;nu++) ;
    for (nr=0;nu+nr<n&&obs[nu+nr].rcv==2;nr++) ;
    
    time=rtk->sol.time; /* previous epoch */
    
    /* rover position by single point positioning */
    if (!pntpos(obs,nu,nav,&rtk->opt,&rtk->sol,NULL,rtk->ssat,msg)) {
        errmsg(rtk,"point pos error (%s)\n",msg);
        
        if (!rtk->opt.dynamics) {
            outsolstat(rtk);
            return 0;
        }
    }
    if (time.time!=0) rtk->tt=timediff(rtk->sol.time,time);
    
    /* single point positioning */
    if (opt->mode==PMODE_SINGLE) {
        outsolstat(rtk);
        return 1;
    }
    /* suppress output of single solution */
    if (!opt->outsingle) {
        rtk->sol.stat=SOLQ_NONE;
    }
    /* precise point positioning */
    if (opt->mode>=PMODE_PPP_KINEMA) {
        pppos(rtk,obs,nu,nav);
        outsolstat(rtk);
        return 1;
    }
    /* check number of data of base station and age of differential */
    if (nr==0||fabs(rtk->rb[0])<0.001||fabs(rtk->rb[1])<0.001||fabs(rtk->rb[2])<0.001) {
        errmsg(rtk,"no base station observation data for rtk\n");
        outsolstat(rtk);
        return 1;
    }
    if (opt->mode==PMODE_MOVEB) { /*  moving baseline */
        
        /* estimate position/velocity of base station */
        if (!pntpos(obs+nu,nr,nav,&rtk->opt,&solb,NULL,NULL,msg)) {
            errmsg(rtk,"base station position error (%s)\n",msg);
            return 0;
        }
        rtk->sol.age=(float)timediff(rtk->sol.time,solb.time);
        
        if (fabs(rtk->sol.age)>TTOL_MOVEB) {
            errmsg(rtk,"time sync error for moving-base (age=%.1f)\n",rtk->sol.age);
            return 0;
        }
        for (i=0;i<6;i++) rtk->rb[i]=solb.rr[i];
        
        /* time-synchronized position of base station */
        for (i=0;i<3;i++) rtk->rb[i]+=rtk->rb[i+3]*rtk->sol.age;
    }
    else {
        rtk->sol.age=(float)timediff(obs[0].time,obs[nu].time);
        
        if (fabs(rtk->sol.age)>opt->maxtdiff) {
            errmsg(rtk,"age of differential error (age=%.1f)\n",rtk->sol.age);
            outsolstat(rtk);
            return 1;
        }
    }
    /* relative potitioning */
    relpos(rtk,obs,nu,nr,nav);
    outsolstat(rtk);
    
    return 1;
}
