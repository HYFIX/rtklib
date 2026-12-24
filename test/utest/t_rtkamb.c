/*------------------------------------------------------------------------------
* t_rtkamb.c : unit test of RTK ambiguity resolution in rtkpos.c
*
* synthetic float states with known integer ambiguities are given to the
* static AR functions (rtkpos.c is included) and the fixed results are
* compared with the truth:
*   test1: IFLC WL/NL AR (resamb_iflc) for GPS L1/L2, GAL E1/E5a, BDS B1I/B3I,
*          QZS L1/L2, rejection of a bad WL, re-pair of a reference without WL
*   test2: restart of SD MW wide-lane average on frequency pair change (udbias)
*   test3: TCAR EWL/WL/NL AR with 3 frequencies (resamb_multistep)
*   test4: IFLC WL gate by MW arc length, NL fix confirmation over epochs and
*          NL bootstrapped success-rate test
*   test5: NL confirmation with reference change and with skipped epochs
*   test6: MW arc length in backward processing and with data gaps (udbias)
*   test7: success rate vs lambda_ex(), SBAS IF noise factor, option reset
*-----------------------------------------------------------------------------*/
#include "../../src/rtkpos.c"

#define NSAT_SYS 6
#define POS0 {-3976219.0,3382372.0,3652512.0}

extern int comb_fix; /* options.c */

static int nfail=0;

#define CHECK(c,...) do { if (!(c)) {nfail++; printf("  FAIL: "); \
    printf(__VA_ARGS__); printf("\n");} } while (0)

/* deterministic pseudo random in [-1,1] */
static double rnd(void)
{
    static uint32_t s=12345u;
    s=s*1103515245u+12345u;
    return ((s>>8)&0xFFFF)/32767.5-1.0;
}
/* init rtk with position states ---------------------------------------------*/
static void init_rtk(rtk_t *rtk, prcopt_t *opt)
{
    double pos[]=POS0;
    int i;
    rtkinit(rtk,opt);
    for (i=0;i<3;i++) {
        rtk->x[i]=pos[i];
        rtk->P[i+i*rtk->nx]=1E-4;
    }
}
/* set float SD bias state -----------------------------------------------------*/
static void set_bias(rtk_t *rtk, int sat, int f, double val, double var,
                     double el)
{
    int j=IB(sat,f,&rtk->opt);
    ssat_t *ss=rtk->ssat+sat-1;
    rtk->x[j]=val;
    rtk->P[j+j*rtk->nx]=var;
    ss->sys=satsys(sat,NULL);
    ss->vsat[f]=ss->half[f]=1;
    ss->lock[f]=20;
    ss->slip[f]=0;
    ss->azel[1]=el;
}
/* test1: IFLC WL/NL AR ------------------------------------------------------*/
static const struct {int sys; const char *name; int prn0; double f1,f2;} sys1[]={
    {SYS_GPS,"GPS L1/L2"  ,1,FREQ1    ,FREQ2    },
    {SYS_GAL,"GAL E1/E5a" ,1,FREQ1    ,FREQ5    },
    {SYS_CMP,"BDS B1I/B3I",6,FREQ1_CMP,FREQ3_CMP},
    {SYS_QZS,"QZS L1/L2"  ,193,FREQ1  ,FREQ2    }
};
#define NSYS1 ((int)(sizeof(sys1)/sizeof(sys1[0])))

/* event before the last call: 1:sat0 lower than others, 2:sat0 gets WL as new
   highest satellite, 3:epoch without AR */
static int event=0;

/* run IFLC AR; badwl: sat index with corrupted WL, nowl: sat without WL,
   arc: MW arc length (s), ncall: calls (epochs), nexp0: expected fixes of the
   last call (-1: all WL-fixed pairs) */
static void test_iflc_ex(int badwl, int nowl, double arc, int ncall, int nexp0,
                         const char *label)
{
    prcopt_t opt=prcopt_default;
    rtk_t rtk;
    double A[MAXSAT]={0},*bias,*xa,f1,f2,ddt,dda;
    int sats[NSYS1][NSAT_SYS],i,k,n,nexp=0,nerr=0;

    opt.mode=PMODE_KINEMA; opt.nf=2; opt.ionoopt=IONOOPT_IFLC;
    opt.modear=ARMODE_CONT; opt.bdsmodear=1; opt.thresar[0]=3.0;
    opt.navsys=SYS_GPS|SYS_GAL|SYS_CMP|SYS_QZS;
    init_rtk(&rtk,&opt);
    rtk.sol.time=epoch2time((double []){2024,6,1,12,0,0});

    for (k=0;k<NSYS1;k++) {
        f1=sys1[k].f1; f2=sys1[k].f2;
        for (i=0;i<NSAT_SYS;i++) {
            int s=satno(sys1[k].sys,sys1[k].prn0+i);
            double N1=(double)((int)(rnd()*1E6)),N2=N1-(int)(rnd()*30.0);
            ssat_t *ss;
            if (s<=0) {printf("satno error %s\n",sys1[k].name); exit(1);}
            ss=rtk.ssat+s-1;
            sats[k][i]=s;

            /* SD IF ambiguity (m) + receiver offset (cancels in DD) */
            A[s-1]=CLIGHT*(f1*N1-f2*N2)/(SQR(f1)-SQR(f2));
            set_bias(&rtk,s,0,A[s-1]+0.37+1E-3*rnd(),1E-6,
                     (80.0-10.0*i)*D2R);

            /* SD MW wide-lane average + receiver WL bias (cancels in DD) */
            ss->wln=20; ss->wlv=19*SQR(0.05);
            ss->wlm=N1-N2+0.31+0.02*rnd();
            ss->wlf[0]=f1; ss->wlf[1]=f2;
            ss->wlarc=arc;
            if (i==badwl) ss->wlm+=0.5;
            if (i==nowl ) ss->wln=0;
        }
    }
    bias=mat(rtk.nx,1); xa=mat(rtk.nx,1);
    for (i=0;i<ncall;i++) {
        if (i==ncall-1) {
            if (event==3) nlepoch(&rtk);
            for (k=0;k<NSYS1;k++) {
                ssat_t *ss=rtk.ssat+sats[k][0]-1;
                if (event==1) ss->azel[1]=20.0*D2R;
                if (event==2) ss->wln=20;
            }
        }
        nlepoch(&rtk);
        n=resamb_iflc(&rtk,bias,xa);
        rtk.sol.time=timeadd(rtk.sol.time,1.0);
    }
    /* expected pairs: all but one per system, minus bad/no-WL satellites */
    for (k=0;k<NSYS1;k++) {
        nexp+=NSAT_SYS-1-(badwl>=0)-(nowl>=0);
    }
    if (nexp0>=0) nexp=nexp0;
    /* fixed DD IF ambiguity vs truth (sat0 of each system as common ref) */
    for (k=0;k<NSYS1;k++) for (i=0;i<NSAT_SYS;i++) {
        int s=sats[k][i],r=-1,j;
        if (rtk.ssat[s-1].fix[0]!=2) continue;
        for (j=0;j<NSAT_SYS;j++) {
            if (j!=i&&rtk.ssat[sats[k][j]-1].fix[0]==2) {r=sats[k][j]; break;}
        }
        if (r<0) continue;
        ddt=A[r-1]-A[s-1];
        dda=xa[IB(r,0,&opt)]-xa[IB(s,0,&opt)];
        if (fabs(dda-ddt)>1E-6) {
            nerr++;
            printf("  %s sat=%d-%d dd fixed=%.6f true=%.6f\n",sys1[k].name,
                   r,s,dda,ddt);
        }
    }
    printf("test1 %-28s: fixed=%2d (expected %2d) ratio=%.1f errors=%d\n",
           label,n,nexp,rtk.sol.ratio,nerr);
    CHECK(n==nexp,"%s: fixed=%d expected=%d",label,n,nexp);
    CHECK(nerr==0,"%s: %d wrong DD ambiguities",label,nerr);

    /* corrupted / no-WL satellites must not be fixed */
    for (k=0;k<NSYS1;k++) {
        if (badwl>=0) CHECK(rtk.ssat[sats[k][badwl]-1].fix[0]!=2,
                            "%s: bad WL sat fixed (%s)",label,sys1[k].name);
        if (nowl >=0&&event!=2) CHECK(rtk.ssat[sats[k][nowl ]-1].fix[0]!=2,
                            "%s: no-WL sat fixed (%s)",label,sys1[k].name);
    }
    free(bias); free(xa);
    rtkfree(&rtk);
}
static void test_iflc(int badwl, int nowl, const char *label)
{
    int nc=iflc_nlconfirm;
    iflc_nlconfirm=1;
    test_iflc_ex(badwl,nowl,1000.0,1,-1,label);
    iflc_nlconfirm=nc;
}
/* test4: WL gate by arc length and NL confirmation ---------------------------*/
static void test_iflc_gates(void)
{
    int nc=iflc_nlconfirm;
    iflc_nlconfirm=1;
    test_iflc_ex(-1,-1,iflc_wlmint-10.0,1,0,"arc < iflcwlmint (no fix)");
    iflc_nlconfirm=3;
    test_iflc_ex(-1,-1,1000.0,2,0,"NL confirm=3, 2 epochs");
    test_iflc_ex(-1,-1,1000.0,3,-1,"NL confirm=3, 3 epochs");
    {
        double qf=iflc_nlqfact;
        iflc_nlconfirm=1;
        iflc_nlqfact=1E3; /* inflated NL covariance: success rate too low */
        test_iflc_ex(-1,-1,1000.0,1,0,"NL success rate < psucc");
        iflc_nlqfact=qf;
    }
    iflc_nlconfirm=nc;
}
/* test5: NL confirmation with reference change/skipped epoch -----------------*/
static void test_confirm(void)
{
    int nc=iflc_nlconfirm;
    iflc_nlconfirm=3;
    event=1; test_iflc_ex(-1,-1,1000.0,4,-1,"reference set lower");
    event=2; test_iflc_ex(-1, 0,1000.0,4,-1,"new highest satellite");
    event=3; test_iflc_ex(-1,-1,1000.0,3, 0,"epoch without AR");
    event=0;
    iflc_nlconfirm=nc;
}
/* test6: MW arc length -------------------------------------------------------*/
static void test_arc(double dt, int n, double gap, double arc, int ok,
                     const char *label)
{
    prcopt_t opt=prcopt_default;
    rtk_t rtk;
    nav_t nav={0};
    obsd_t obs[2]={{{0}}};
    gtime_t t=epoch2time((double []){2024,6,1,0,0,0});
    int sat=satno(SYS_GPS,5),iu[1]={0},ir[1]={1},sv[1],i,k;
    ssat_t *ss;

    opt.mode=PMODE_KINEMA; opt.nf=2; opt.ionoopt=IONOOPT_IFLC;
    init_rtk(&rtk,&opt);
    sv[0]=sat; ss=rtk.ssat+sat-1;
    rtk.x[IB(sat,0,&opt)]=1.0;
    rtk.P[IB(sat,0,&opt)*(rtk.nx+1)]=1.0;
    for (i=0;i<n;i++) {
        for (k=0;k<2;k++) {
            obs[k].time=t; obs[k].sat=sat; obs[k].rcv=k+1;
            obs[k].code[0]=CODE_L1C; obs[k].code[1]=CODE_L2W;
            obs[k].P[0]=2.2E7+k*10.0; obs[k].P[1]=2.2E7+k*10.0+2.0;
            obs[k].L[0]=obs[k].P[0]*FREQ1/CLIGHT+1000.0;
            obs[k].L[1]=obs[k].P[1]*FREQ2/CLIGHT+800.0;
        }
        ss->outc[0]=0; /* phase tracked (reset by relpos()) */
        udbias(&rtk,dt,obs,sv,iu,ir,1,&nav);
        t=timeadd(t,i==0&&gap>0.0?gap:dt);
    }
    printf("test6 %-26s: wln=%d arc=%.0f (expected %.0f) ok=%d\n",label,
           ss->wln,ss->wlarc,arc,wlok(ss,iflc_wlminn));
    CHECK(fabs(ss->wlarc-arc)<1E-6,"%s: arc=%.3f",label,ss->wlarc);
    CHECK(wlok(ss,iflc_wlminn)==ok,"%s: wlok",label);
    rtkfree(&rtk);
}
/* test7: success rate, noise factor, option reset ----------------------------*/
static void test_misc(void)
{
    prcopt_t opt=prcopt_default;
    double A[64],Q[64],a[8]={0},F[16],s[2],ps,ps0,k,dmax=0.0,qf=iflc_nlqfact;
    int i,j;

    iflc_nlqfact=1.0;
    for (j=0;j<200;j++) {
        for (i=0;i<64;i++) A[i]=0.15*rnd();
        matmul("NT",8,8,8,1.0,A,A,0.0,Q);
        for (i=0;i<8;i++) Q[i*9]+=1E-3;
        if (lambda_ex(8,2,a,Q,F,s,&ps0)) continue;
        ps=nlsucc(8,Q);
        if (fabs(ps-ps0)>dmax) dmax=fabs(ps-ps0);
    }
    iflc_nlqfact=qf;
    printf("test7 success rate: max diff to lambda_ex()=%.1e\n",dmax);
    CHECK(dmax<1E-6,"success rate differs from lambda_ex()");

    k=(pow(FREQ1,4)+pow(FREQ5,4))/SQR(SQR(FREQ1)-SQR(FREQ5));
    CHECK(fabs(iffact(SYS_SBS,&opt)-k)<1E-9,"SBAS noise factor");

    iflc_nlconfirm=1; iflc_nlpsucc=0.0; iflc_wlminn=99;
    partial_ar=0; par_minamb=9; bie_ar=0;
    str2opt(searchopt("pos2-combfix",sysopts),"both");
    setsysopts(&opt,NULL,NULL);
    CHECK(iflc_nlconfirm==1&&iflc_wlminn==99,"options lost by setsysopts()");
    CHECK(!partial_ar&&par_minamb==9&&!bie_ar&&
          comb_fix==COMBFIX_BOTH,"AR flags lost by setsysopts()");
    resetsysopts();
    CHECK(iflc_nlconfirm==3&&iflc_nlpsucc==0.999&&iflc_wlminn==10,
          "options not reset");
    CHECK(partial_ar==1&&par_minamb==4&&bie_ar==1&&
          comb_fix==COMBFIX_ANY,"AR flags not reset");
}
/* test2: MW average restart on frequency pair change -------------------------*/
static void test_mwreset(void)
{
    prcopt_t opt=prcopt_default;
    rtk_t rtk;
    nav_t nav={0};
    obsd_t obs[2]={{{0}}};
    gtime_t t0=epoch2time((double []){2024,6,1,0,0,0});
    int sat=satno(SYS_GPS,5),iu[1]={0},ir[1]={1},sv[1],k,cnt;
    double f1=FREQ1,f2=FREQ2,rho=2.2E7;

    opt.mode=PMODE_KINEMA; opt.nf=2; opt.ionoopt=IONOOPT_IFLC;
    opt.modear=ARMODE_CONT;
    init_rtk(&rtk,&opt);
    sv[0]=sat;

    for (k=0;k<2;k++) {
        obs[k].time=t0; obs[k].sat=sat; obs[k].rcv=k+1;
        obs[k].code[0]=CODE_L1C; obs[k].code[1]=CODE_L2W;
        obs[k].P[0]=rho+k*10.0; obs[k].P[1]=rho+k*10.0+2.0;
        obs[k].L[0]=obs[k].P[0]*f1/CLIGHT+1000.0;
        obs[k].L[1]=obs[k].P[1]*f2/CLIGHT+800.0;
    }
    rtk.ssat[sat-1].sys=SYS_GPS;
    rtk.ssat[sat-1].azel[1]=45.0*D2R;
    rtk.x[IB(sat,0,&opt)]=1.0; /* existing phase bias: no re-initialization */
    rtk.P[IB(sat,0,&opt)*(rtk.nx+1)]=1.0;

    for (cnt=0;cnt<2;cnt++) {
        ssat_t *ss=rtk.ssat+sat-1;
        ss->wln=15; ss->wlm=5.0; ss->wlv=1.0;
        ss->wlf[0]=f1; ss->wlf[1]=cnt==0?f2:FREQ5; /* 2nd: previous pair L1/L5 */
        udbias(&rtk,1.0,obs,sv,iu,ir,1,&nav);
        if (cnt==0) {
            printf("test2 same frequency pair       : wln 15 -> %d (expected 16)\n",
                   ss->wln);
            CHECK(ss->wln==16,"MW average not continued: wln=%d",ss->wln);
        }
        else {
            printf("test2 changed frequency pair    : wln 15 -> %d (expected 1), "
                   "wlf2=%.0f\n",ss->wln,ss->wlf[1]);
            CHECK(ss->wln==1,"MW average not restarted: wln=%d",ss->wln);
            CHECK(ss->wlf[1]==f2,"wlf not updated");
        }
        obs[0].time=obs[1].time=t0=timeadd(t0,1.0);
    }
    rtkfree(&rtk);
}
/* test3: TCAR EWL/WL/NL with 3 frequencies ------------------------------------*/
static void test_tcar(void)
{
    prcopt_t opt=prcopt_default;
    rtk_t rtk;
    double N[MAXSAT][3]={{0}},*bias,*xa,ddt,dda;
    int sats[NSAT_SYS],i,f,n,nerr=0;

    opt.mode=PMODE_KINEMA; opt.nf=3; opt.ionoopt=IONOOPT_BRDC;
    opt.modear=ARMODE_TCAR; opt.thresar[0]=3.0; opt.navsys=SYS_GPS;
    init_rtk(&rtk,&opt);

    for (i=0;i<NSAT_SYS;i++) {
        int s=satno(SYS_GPS,1+i);
        sats[i]=s;
        for (f=0;f<3;f++) {
            /* SD ambiguity (cycle), float noise 0.03 cycle */
            N[s-1][f]=(double)((int)(rnd()*1E5));
            set_bias(&rtk,s,f,N[s-1][f]+0.03*rnd(),f==0?2E-3:1E-2,
                     (80.0-10.0*i)*D2R);
        }
    }
    bias=mat(rtk.nx,1); xa=mat(rtk.nx,1);
    n=resamb_multistep(&rtk,bias,xa);

    for (i=1;i<NSAT_SYS;i++) for (f=0;f<3;f++) {
        int r=sats[0],s=sats[i];
        ddt=N[r-1][f]-N[s-1][f];
        dda=xa[IB(r,f,&opt)]-xa[IB(s,f,&opt)];
        if (fabs(dda-ddt)>0.01) {
            nerr++;
            printf("  sat=%d-%d L%d dd fixed=%.3f true=%.0f\n",r,s,f+1,dda,ddt);
        }
    }
    printf("test3 TCAR GPS L1/L2/L5         : NL fixed=%d (expected %d) "
           "errors=%d\n",n,NSAT_SYS-1,nerr);
    CHECK(n==NSAT_SYS-1,"TCAR fixed=%d expected=%d",n,NSAT_SYS-1);
    CHECK(nerr==0,"TCAR: %d wrong DD ambiguities",nerr);
    free(bias); free(xa);
    rtkfree(&rtk);
}
int main(void)
{
    test_iflc(-1,-1,"4 systems");
    test_iflc( 3,-1,"4 systems, 1 bad WL/system");
    test_iflc(-1, 0,"4 systems, ref without WL");
    test_mwreset();
    test_tcar();
    test_iflc_gates();
    test_confirm();
    test_arc(  1.0,400,0.0,399.0,1,"forward 1 Hz");
    test_arc( -1.0,400,0.0,399.0,1,"backward 1 Hz");
    test_arc( 30.0, 11,0.0,300.0,1,"forward 30 s");
    test_arc(  1.0, 10,300.0,68.0,0,"300 s gap");
    test_misc();
    printf("%s (%d failure%s)\n",nfail?"FAILED":"OK",nfail,nfail==1?"":"s");
    return nfail?1:0;
}
