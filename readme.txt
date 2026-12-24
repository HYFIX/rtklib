#
#  RTKLIB 2.4.3 Betas
#

DESCRIPTION

The development branch for RTKLIB 2.4.3.

UPDATE HISTORY

2026/08/10  HYFIX fork  str2str QC extensions:
                        add -dec option to str2str to display RTCM2/RTCM3 packet
                          decode info in real-time (routes to stderr when stdout
                          is used for binary relay output)
                        add -roti option to str2str to compute Rate of TEC Index
                          (ROTI, TECU/min) per satellite using geometry-free carrier
                          phase combination with 5-minute sliding window
                        add -mp option to str2str to compute TEQC-style pseudorange
                          multipath (MP1/MP2, metres) per satellite using arc-level
                          mean removal; prints TEQC QC summary table on exit
                        add -rptint <sec> option (default 60s) for periodic ROTI
                          and MP report tables in structured human-readable format
                        add -dur <sec> option to run str2str for a fixed duration
                          then exit cleanly and print the final TEQC summary
                        fix: RTCM byte-level decode activated in strsvrthread for
                          ROTI/MP when no format converter is configured (pure relay)
                        fix: dynamic dual-frequency carrier selection in update_roti
                          and update_mp; scans all NFREQ slots rather than assuming
                          L1=index-0 / L2=index-1 (supports L1/L5 receivers)
                        add multi-step and partial AR ambiguity resolution options
                          to rtkrcv with BIE ambiguity estimator (default)
                        add EKF state feedback guard: updates main filter only after
                          full validation of final resolution step

2026/08/10  HYFIX fork  perf: optimize ROTI (Rate of TEC Index) calculation
                          in streamsvr.c using Welford's online variance
                          algorithm; replaces the per-satellite sliding
                          window buffer with O(1) running statistics,
                          cutting ROTI memory use by ~99% and per-epoch
                          processing to O(1) instead of O(window size)

2026/08/31  HYFIX fork  fix: BDS SSR orbit/clock corrections never match
                          broadcast ephemeris:
                        satpos_ssr() compared eph->iode (broadcast AODE, 5
                          bits) directly against ssr->iode for every
                          constellation uniformly, but for BDS that SSR
                          field is not the broadcast IODE -- it's a
                          toe-modulo-derived value per the RTCM3 SSR spec,
                          with the real matching key (iodcrc, a 24-bit
                          ephemeris CRC) decoded by rtcm3.c but never applied
                          anywhere in this file; the mismatch means the
                          exact-IODE match essentially never succeeds, so
                          BDS satellites silently never benefit from SSR
                          corrections regardless of freshness, degrading
                          silently to broadcast-only accuracy for the whole
                          constellation
                        until iodcrc-based matching is implemented, fall
                          back to seleph()'s own nearest-toe selection for
                          BDS (iode=-1), the same "no reliable exact IODE"
                          treatment SBAS already gets unconditionally via
                          selseph()

2026/08/31  HYFIX fork  fix: BDS SSR field-width corruption and missing RTCM
                          1265-1270 phase-bias dispatch:
                        decode_ssr1()/decode_ssr4() used the SBAS field
                          layout (ni=10/nj=24) for BDS too, over-consuming 16
                          bits per satellite and shifting every subsequent
                          field -- corrupting the orbit/clock corrections
                          themselves, not just IODE; BDS's real layout is
                          DF470 (10-bit toe modulo) + DF471 (8-bit IOD), no
                          IODCRC (that's SBAS-only, DF469); fixed to
                          ni=10/nj=8, with the two fields swapped after
                          reading so ssr.iode ends up holding the real IOD
                          (verified against BNC 2.13.6 clock_orbit_rtcm.cpp
                          T_BDS_TOEMOD/T_BDS_IOD bit definitions)
                        add the missing case dispatch for RTCM message types
                          1265-1270 (SSR phase bias, GPS/GLONASS/Galileo/
                          QZSS/SBAS/BDS) in decode_rtcm3() -- decode_ssr7()
                          itself was present and complete but unreachable
                          from an actual RTCM3 SSR stream, only from
                          IGS-SSR (4076) subtypes; numbering per BNC 2.13.6
                          clock_orbit_rtcm.h (PBTYPE_BASE=1265, then
                          GPS/GLO/GAL/QZS/SBAS/BDS in order)

2026/09/09  HYFIX fork  add RTCM3 MSM1/MSM2/MSM3 decoder support:
                        add decode_msm1/2/3 (compact pseudorange, compact
                          phaserange, and compact pseudorange+phaserange) in
                          rtcm3.c, matching the encoder-side support that
                          already existed in rtcm3e.c
                        wire message numbers x071-x073 (GPS/GLONASS/Galileo/
                          SBAS/QZSS/BeiDou/NavIC) to the new decoders; these
                          were previously routed to an "unsupported" stub
                        note: MSM1-3 satellite data carries only the 10-bit
                          modulo-1ms rough range (no 8-bit integer-ms field),
                          so decoded ranges are correct only modulo ~299792m
                          unless combined with a paired MSM4-7 message, per
                          the RTCM MSM1-3 message design

2026/09/09  HYFIX fork  add -console option to rtkrcv to enable the local
                          interactive console on stdin/stdout; disabled by
                          default so rtkrcv can run headless (e.g. under a
                          service manager) without a console reading stdin;
                          the -d terminal device option now requires
                          -console, and the -p telnet console is unaffected

2026/09/24  HYFIX fork  fix: MSM7 CNR scale for XONA (SYS_LEO) satellites:
                          XONA's proprietary ICD specifies 1/8 dB-Hz
                          resolution for the 10-bit high-resolution CNR
                          field in MSM7, whereas RTCM 10403.3 specifies
                          1/16 dB-Hz for all standard constellations;
                          using the wrong scale halved every reported SNR
                          value for XONA satellites, biasing SNR masking
                          and signal quality weighting in the RTK engine;
                          decode_msm7() now branches on sys==SYS_LEO to
                          apply 0.125 instead of 0.0625

2026/09/24  HYFIX fork  feat: multi-frequency RTK constellation signal plan:
                          add selfreqidx() in rtkpos.c to map RTK frequency
                          slots (f=0..nf-1) to specific physical signal codes
                          per constellation based on nf (1 to 6):
                            nf=2: GPS L1+L2, GLO G1+G2, GAL E1+E5b,
                                  BDS B1I+B3I, QZS L1+L2
                            nf=3: GPS L1+L2+L5, GLO G1+G2, GAL E1+E5b+E5a,
                                  BDS B1I+B3I+B2a, QZS L1+L2+L5
                            nf=4: GAL E1+E5b+E5a+E6, BDS B1I+B3I+B2a+B2b,
                                  QZS L1+L2+L5+L6
                            nf=5: GAL E1+E5b+E5a+E6+E5ab,
                                  BDS B1I+B3I+B2b+B2a+B1C
                            nf=6: BDS B1I+B3I+B2b+B2a+B1C+B2ab
                          support alternate dual-frequency option (L1+L5) via
                          freqopt=1; update detslp_ll, udbias, zdres_sat, and
                          relpos to route phase/code/snr/lli accesses through
                          selfreqidx()

2014/09/07  2.4.3 b1  add 3-panel and veritical-panel modes for RTKNAVI
                      add sky image overlay to skyplot for RTKPLOT
                      fix invalid identification of obs type "C2" (#113)
                      fix invalid format of saved image by RTKPLOT (#114)
2014/10/21  2.4.3 b2  add pos2-bdsarmode for beidou amb-res option
                      add beidou amb-res option for rtknavi and rtkpost
                      support stdin/stdout if -in/-out omitted in str2str
                      strtok() -> strtok_r() in expath() for thread-safe
                      fix problem on week rollover in rtcm 2 type 14
                      fix problem on reading "C2" in rinex 2.12
                      fix bug on clock error variance in peph2pos()
                      fix bug on P0(a[3]) computation in tide_oload()
                      fix bug on m2 computation in tide_pole()
                      fix bug on receiver option -GL*,-RL*,-JL* for javad
                      fix bug on receiver option -GL*,-RL*,-EL* for novatel
2014/10/24  2.4.3 b3  fix bug on beidou amb-res with pos2-bdsarmode=0
                      fix bug on return of var_uraeph() if ura<0||15<ura
2014/11/08  2.4.3 b4  fix getconfig error (87) with bluetooth device
                      fix bug on ar-degradation by unhealthy satellites
                      support qzss navigation subframes by decode_frame()
                      add receiver option -RT_INP for rtcm3
                      support message RXM-RAWX and RXM-SFRBX for u-blox
                      add option -a, -i and -o for str2str
                      merge updates of src/rcv/rt17.c (pull-req #45)
2014/11/09  2.4.3 b5  support glonass, qzss and beidou for skytraq
2016/01/23  2.4.3 b6  merge 2.4.2 p11 bug fixes
                      update ppp/ppp-ar features
                      support septentrio
2016/01/26  2.4.3 b7  fix bugs #126,#127,#128,#129,#130,#131
2016/01/28  2.4.3 b8  support galileo navigation data in u-blox RXM-SFRBX
2016/05/10  2.4.3 b9  unsupport ppp-ar features
2016/05/25  2.4.3 b10 fix several bugs
                      update data/TLE_GNSS_SATNO.txt
                      repository for RTKLIB/bin is moved to new RTKLIB_bin to
                      reduce repository size.
                      septentrio.c is updated by Apr 6 ver by JensReimann.
2016/06/12  2.4.3 b11 fix several bugs
                      support solution ground track pane in rtknavi
                      support gpx conversion function to rtkpost and pos2kml
                      support shapefile in rtkplot
                      add data/ubx_m8p_ref_glo/bds_1hz.cmd
2016/06/21  2.4.3 b12 support GPX format as waypoints of RTKPLOT
                      add menu Map Layer of RTKPLOT
                      support solution status format as input of RTKPLOT
                      support solution status format as output of RTKNAVI
2016/07/19  2.4.3 b13 support IRNSS
                      support RINEX 3.03
                      add src/rcv/cmr.c
                      add half-cycle vaild check for ublox ubx-trk-meas
                      add leap second before 2017/1/1 00:00:00
                      support averaging single pos as base position
2016/07/22  2.4.3 b14 fix a fatal bug for baseline analysis
2016/07/29  2.4.3 b15 merge Qt port by JensReimann
                      add output of received stream to tcp port for serial
                      nename api compress() -> rtk_uncompress()
                      nename api crc16()    -> rtk_crc16()
                      nename api crc24q()   -> rtk_crc24q()
                      nename api crc32()    -> rtk_crc32()
2016/07/31  2.4.3 b16 fix several bugs
                      improve draw speed of gis data in rtkplot
                      add tcp output option of input stream from serial output
                      add command of serial output
                      add out-outsingle, out-maxsolstd options
                      add commands for u-blox M8P
2016/08/20  2.4.3 b17 fix several bugs
                      merge pull request #180
                      merge pull request #199
                      merge pull request #206
                      binary ap compiled by C++ builder 10.1 Berlin
                      add ap rtkpost_win64, rtknavi_win64, rnx2rtkp_win64
                      add ap rtkpost_win64, rtknavi_win64, rnx2rtkp_win64
2016/08/20  2.4.3 b18 fix #134 (loss-of-lock not recognized in RTCM MSM 6 or 7)
2016/08/29  2.4.3 b19 add option -STD_SLIP for u-blox receiver driver
                      fix on half-cyc valid for sbas in u-blox trkmeas
                      update kelper terminate condition for alm2pos(),eph2pos()
                      fix bug on week overflow in time2gpst(),gpst2time()
                      fix bug on starting serial thread for windows
                      fix bug on mark and path in Google Earth view of RTKPLOT
                      add protocol analysis in input stream monitor of STRSVR
                      add window size extension of RTKPOST and RTKCONV
2016/09/03  2.4.3 b20 add ntrip caster functions
2016/09/05  2.4.3 b21 fix several bugs
2016/09/06  2.4.3 b22 fix several bugs
                      add app/str2str/run_cast.sh for ntrip caster control 
2016/09/06  2.4.3 b23 fix several bugs
                      add -sys option for rnx2rtkp
                      add 4- and 5-panel modes for rtknavi
2016/09/19  2.4.3 b24 fix several bugs
                      change api rtksvrstart()
                      add minimized panel mode of rtklaunch
                      add relay back message of output streams to strsvr
                      add option -b to str2str
                      support multiple remote console connections by rtkrcv
                      add option -w to rtkrcv
2016/09/25  2.4.3 b25 fix several bugs
                      add ap rtkvideo
                      add ap rtkvplayer
                      change build environment to C++ builder 10.1 Berlin
2016/10/01  2.4.3 b26 fix several bugs
                      change api rtksvrstart(), strsvrstart()
                      support udp server and client for stream types
                      support periodic receiver commands by rtknavi, strsvr
2017/04/25  2.4.3 b27 fix several bugs
2017/05/26  2.4.3 b28 fix bug on decoding skytraq extended raw message
                      add rcv/tersus.c to support tersus BX306
2017/09/02  2.4.3 b29 fix bugs
2018/10/10  2.4.3 b30 support u-blox zed-f9p
                      support api-key for gmview of rtkplot
                      improve galileo sisa, i/nav and f/nav hadling
                      fix many bugs
2018/11/05  2.4.3 b31 update rtcm mt for beidou ephemeirs (1047->1042)
                      fix bug on default stream playback speed (= 0)
                      fix bug on stream file playback as slave mode
                      fix bug on timeset() in gpst instead of utc
                      fix problem on invalid time in message monitor for rtcm 3
                      fix problem on number of cell-mask overflow for rtcm msm (#143)
                      fix problem on missing QZSS L2C signal for u-blox rxm-rawx
2019/05/10  2.4.3 b32 support beidou C36-37 (#145)
                      fix bug on dropping message on tcp stream (#144)
                      save galileo E5b data to obs index 2 in struct obs_t
                      disable ambiguity resolution of gps-qzss for rel-positioning
                      add test of i/nav word type 5 on reading galileo ephemeris
                      support u-blox zed-f9p rxm-rawx, rxm-sfrbx
2019/08/19  2.4.3 b33 support galileo sisa index for reading rinex nav data
                      support binex upgraded galileo ephemeris (0x01-14)
                      support 460800 and 921600 bps for serial stream
                      fix bug on return value of resamb_LAMBDA() error
2020/12/30  2.4.3 b34
    GENERAL:
        NavIC (IRNSS) completely supported.
        RINEX 3.04 supported. BDS-3 and QZSS new signals added.
        RTCM 3.3 amendment-1 supported. MT1041/1131-7 (NavIC ephemeris/MSM) added.
        RTCM3 MT1230 (GLONASS code-phase biases) supported.
        RTCM3 MT4076 (IGS SSR) supported.
        GNSS singal ID changed: L1,L2,L5/3,L6,L7,L8,L9 -> L1,L2,L3,L4,L5.
        Only Windows 64bit APs supported. 32bit APs deleted. 
        Windows scaled DPI APs supported for different DPI screens.
        Directories RTKLIB/app and RTKLIB/data reorganized.
        License clarified. See RTKLIB/LICENSE.txt.
        Bugs and problems fixed including GitHub Issues:
          #461,#477,#480,#514,#540,#547,#555,#560.
    LIBRARY API:
        The following APIs added:
          code2freq(),sat2freq(),code2idx(),timereset(),setseleph(),getseleph(),
          decode_gal_fnav(),decode_irn_nav()
        The following APIs modified:
          obs2code(),code2obs(),setcodepri(),getcodepri(),tickget(),traceb(),
          getbitu(),getbits(),setbitu(),getbits(),rtk_crc32(),rtk_crc24q(),
          rtk_crc16(),docode_word(),decode_frame(),test_glostr(),decode_glostr(),
          decode_bds_d1(),decode_bds_d2(),decode_gal_inav(),input_raw(),input_oem4(),
          input_oem3(),input_ubx(),input_ss2(),input_cres(),input_stq(),gen_ubx(),
          gen_stq(),gen_nvs(),input_rtcm2(),input_rtcm3(),gen_rtcm3(),inputsol(),
          outprcopts(),outsolheads(),outsols(),outsolexs(),outnmea_rmc(),
          out_nmea_gga(),outnmea_gsa(),outnmea_gsv(),sbsdecodemsg(),strread(),
          strwrite(),strsvrstart(),strsvrstat(),showmsg()
        The following APIs deleted:
          lam_carr[],satwavelen(),csmooth(),satseleph(),input_gw10(),input_cmr(),
          input_tersus(),input_lexr(),input_gw10f(),input_cmrf(),input_tersusf(),
          input_lexrf(),gen_lexr(),strgetsel(),strsetsel(),strsetsrctbl(),
          pppcorr_read(),pppcorr_free(),pppcorr_trop().pppcorr_stec(),
          stsvrsetsrctbl(),init_imu(),input_imu(),lexupdatecorr(),lexreadmsg(),
          lexoutmsg(),lexconvbin(),lexeph2pos(),lexioncorr()
        The following types modified:
          obsd_t,eph_t,nav_t,rtcm_t,rnxctr_t,prcopt_t,rnxopt_t,ssat_t,raw_t,strsvr_t
        The following types deleted:
          lexmsg_t,lex_t,lexeph_t,lexion_t,stec_t,trop_t,pppcorr_t,exterr_t,
          half_cyc_t,imud_t,imu_t
    RECEIVER SUPPORTS:
        BINEX NavIC/IRNSS in raw observation data (0x7f-05) supported.
        BINEX IRNSS decoded ephemeris (0x01-07) supported.
        BINEX station info in site metadata (0x00) supported.
        NovAtel OEM7 supported including the following messages:
          RANGEB(43),RANGECMPB(140),RAWEPHEM(41),IONUTCB(8),RAWWAASFRAMEB(287),
          RAWSBASFRAMEB(973),GLOEPHEMERISB(723),GALEPHEMERISB(1122),GALIONOB(1127),
          GALCLOCKB(1121),QZSSRAWEPHEMB(1331),QZSSRAWSUBFRAMEB(1330),QZSSIONUTCB(1347),
          BDSEPHEMERISB(1696),NAVICEPHEMERISB(2123)
        Codes for Septentrio SBF re-written to support Mosaic-X5.
        Septentrio SBF supported including the following messages:
          MEAESPOCH(4027),GPSRAWCA(4017),GLORAWCA(4026),GALRAWFNAV(4022),
          GALRAWINAV(4023),GEORAWL1(4020),BDSRAW(4047),QZSRAWL1CA(4066),
          NAVICRAW(4093)
        u-blox UBX-CFG-VALDEL,VALGET,VALSET messages supported.
        u-blox UBX-RXM-RAWX half-cycle phase shift for BDS GEO satellites added.
        u-blox UBX-RXM-RAWX QZSS L1S supported.
    RTKPLOT:
        Leaflet and standard map tiles (OpenSteetMap etc.) supported in Map View.
        Initial loaded shape files supported.
        Residuals to elevation (Resid-EL) Plot added to solution plots.
        Positions files (.pos) supported by menu Open Waypoint.
        Sliderbar for solution animation widely expanded.
        Line and Fill colors supported in Map Layer dialog.
        TEQC no longer supported for observation data QC. Menu Obs Data QC deleted.
        GE (Google Earth) view, menus and button deleted.
    RTKCONV:
        RINEX 3.04 output supported.
        RINEX NAV BDSA/B and IRNA/B IONOS CORR output supported.
        RINEX NAV GLUT, GAUT, QZUT, BDUT and IRUT TIME SYS CORR output supported.
        RINEX NAV DT_LSF, WN_LSF and DN for LEAP SEC output supported.
        RINEX version check added to exclude unsupported systems and signals.
        Always two-pass processing. Option Scan Obs Types deleted.
        Option Phase Shift added to align carrier phases to refernece signals.
        Option GLONASS FCN added for receiver logs without FCN info like RTCM3 MSM4.
        Default receiver log time obtained from the time-tag file if it exists.
        Recursive new directory generation supported.
        High resolution (16bit) C/N0 suppored.
        Switch of reference stations supported in a RTCM3 log file.
        Format GW10, CMR/CMR+ and TERSUS for receiver logs no longer supported. 
        RINEX 2.12 QZS extension no longer supported.
        LEX log output no longer supported.
    STRSVR:
        Maximum 6 output streams supported.
        Input Log and Output Return Log supported.
        MT1131-7,1041 and 1230 supported for RTCM3 conversion.
        Galileo I/NAV and F/NAV are separately handled in RTCM3 conversion.
        Protocol HTTP/1.1 accepted by NTRIP caster mode.
        Button Get Mountp added in NTRIP Client Options dialog.
        Button Mountp Options added in NTRIP Caster Options dialog.
    RTKPOST:
        TGD and BGD handling improved for Galileo and BDS.
        Always L1-L2 (E1-E5b for Galileo, B1-B2 for BDS) used for Iono-Free LC. 
        Always I/NAV used for Galileo orbits and clocks.
        SP3-d format for precise ephemerides supported.
        CPU usage much improved in SD to DD conversion for ambiguity resolution.
        OpenBLAS linked instead of Intel MKL for fast-matrix computation.
        Option QZSS LEX and Input STEC for ionos-correction no longer supported.
        Option Input ZTD for troposphere correction no longer supported.
        AP RTKPOST_WIN64 and RTKPOST_MKL deleted.
    SRCTBLBROWS:
        Leaflet and OpenStreetMap used instead of Google Maps in Stream Map.
    RTKNAVI:
        NMEA talker ID GQ and GI (NMEA 0183 4.11) for QZSS and NavIC supported.
        NMEA GQ/GB/GI-GSA/GSV sentences supported.
        Option Panel Font added.
        Menus reorganized in RTK Monitor.
        Menu Station Info added to RTK Monitor.
        Satellite positions in Skyplot by TLE data no longer supported.
        Menu LEX and Iono Correction deleted from RTK Monitor.
        AP RTKNAVI_WIN64 deleted.
    RTKGET:
        Data source URL https://... and ftps://... supported.
        Wild-card (*) in file path of data source URL supported.
        Compressed RINEX files with extension .crx or .CRX supported.
    CONVBIN:
        Option -scan forced. Option -noscan deleted.
        Most of new features for RTKCONV involved but not completed.
    RNX2RTKP:
        Most of new features for RTKPOST involved but not completed.
    RTKRCV:
        Most of new features for RTKNAVI involved but not completed.
    STR2STR:
        Most of new features for STRSVR involved but not completed.
    RTKVIDEO and RTKVPLALER:
        APs deleted.
    DATA:
        TLE_GNSS_SATNO.txt, URL_LIST.txt and ant/igs14.atx updated.
    
    LIMITATIONS:
        QT ported APs are just moved to RTKLIB/app/qtapp but not maintained.
        Documents in RTKLIB/doc are not updated.

2026/05/08  2.4.3 b35
   supoort convbin and rnx2rtkp CMakeLists.txt
   support convbin and rnx2rtkp vs projects
   support BDS signals in rtcm3.c
   support staid in sol_t struct in rtklib.h, solution.c
   support rtcm file (readrtcm) in rnx2rtkp, rtklib.h (tr in prcopt_t struct in rtklib.h)
   support LEO/XONA X1 and X5
   disable console printf at search in lambda.c
   disable galileo check at seleph in ephemeris.c
   make ephclk, ephpos extern in ephemeris.c, rtklib.h
   make getbitg, getbits_38 extern in rtcm3.c, rtklib.h
   make set38bits extern in rtcm3e.c, rtklib.h
   fix warning at satpos_sbas in ephemeris.c
   fix warning at decode_measepoch in septentrio.c
   fix bug at rescode in pntpos.c
   fix bug at sisa_index in rinex.c
   fix bug at rtkpos in rtkpos.c
   fix linefeed at outheader in postpos.c
   fix WIN32 macro for 64 bit system in rtklib.h, rtkcmn.c, download.c, rtksvr.c, stream.c, streamsvr.c
   fix bug if GLO and SBS not enabled at init_raw and init_rtcm in rcvraw.c and rtcm.c
   fix possible \r\n in rtcm 1007, 1008, 1033 message (rtcm3.c)
   remove getbitg in rcvraw.c
   remove duplicate epoch at convrnx_s in convrnx.c
   default GLONASS satellite frequency channel number (get_glo_fcn_default in rtklib.h, rtkcmn.c, sat2freq in rtkcmn.c, init_rtcm in rtcm.c)
   default GPS DCB from 2W to 2X (rtcm3.c) used in save_msm_obs
   output debug msg in rtcm decoder (rtcm3.c)

   
2026/07/24  2.4.3 b36
   RTKRCV:
      refactor console app to compile natively on Windows, Linux and macOS (native console i/o, thread/mutex wrappers)
      add command line overrides: -mode, -nf, -basepos, -sys, -soltype, -sol, -screen, -armode, -rawlog, -par/-nopar, -bie/-nobie
      fix null pointer crash in console/vt handling
   AMBIGUITY RESOLUTION:
      add 3-step/2-step sequential (widelane/narrowlane) ambiguity resolution
      add partial ambiguity resolution (pos2-partialar) and make it the default
      stabilize EKF and multi-step/partial AR: 10-epoch lock-count filter before allowing a fix, 1e-4 diagonal loading on subset covariance, variance-based subset ordering
      restrict EKF state feedback to successful, fully-resolved fixed epochs only, preventing filter contamination from float/partial-fix transients
      add best integer equivariant (BIE) estimator (pos2-bie, -bie/-nobie) as an alternative to ILS integer fixing, weighting the top LAMBDA candidates by likelihood instead of hard-fixing to the single best candidate; enabled by default
   RAW LOGGING:
      add optional raw stream logging (-rawlog): one log file per input stream (rover/base/eph), named <gps-time>-<mountpoint>.log with GPS time (not local time) in the file name and in the $GEOD record header
      rotate raw log files every GPS hour instead of one file per session
      open raw log files lazily on first data per stream instead of eagerly at server start, so a slow-to-connect NTRIP stream no longer loses its entire log
      open raw log files in binary mode; text mode on Windows silently rewrote 0x0A bytes inside the raw payload to 0x0D 0x0A, corrupting frames and causing spurious CRC failures / data gaps downstream
   BUILD:
      ignore build/ and log/ output directories in .gitignore


2026/11/06  HYFIX fork  fix: SSR phase-bias PPP-AR review fixes
                        - ppp: apply SSR code bias only with SSR ephemeris
                          option and only when the pseudorange is present
                        - ppp_ar: exact fit (best residual 0) no longer
                          rejected by the ratio test
                        - rtcm3: SSR7 keeps last integer/discontinuity
                          indicators for signals absent from a message
                          (no spurious ambiguity resets)
                        - ephemeris: BDS SSR IOD computed on BDT time scale
                        - rtklib.h: shared MAXAGESSR_BIAS (ssr bias max age)

2026/12/18  HYFIX fork  feat: ambiguity resolution for iono-free (IFLC) RTK
 - 2026/12/21           (pos1-ionoopt=dual-freq) by wide-lane/narrow-lane:
                        - WL fixed by the averaged Melbourne-Wubbena LC, NL by
                          LAMBDA with ratio test and partial AR
                        - NL bootstrapped success-rate test, confirmation of
                          NL fixes over consecutive epochs, min MW arc length
                        - iono-free measurement variance by the exact noise
                          factor per system and frequency pair
                        - GLONASS (FDMA) is excluded
                        fix: WL-NL and TCAR constraint solvers used a wrong
                          matrix layout (false fixes)
                        fix: partial AR min subset size by pos2-parminamb
                          instead of pos2-arminfix
                        fix: BIE falls back to ILS and partial AR if the ratio
                          test fails, fix-and-hold works with BIE
                        options added (default in parentheses):
                          pos2-parminamb     (4)     min DD ambiguities of
                                                     partial AR subset
                          pos2-iflcwlminn    (10)    min MW samples to fix WL
                          pos2-iflcwlmaxfrac (0.25)  max fraction of WL (cyc)
                          pos2-iflcwlmaxsig  (0.15)  max std of WL mean (cyc)
                          pos2-iflcwlminstd  (0.2)   min std of MW sample (cyc)
                          pos2-iflcwltau     (60)    MW correlation time (s)
                          pos2-iflcwlmint    (300)   min MW arc to fix WL (s)
                          pos2-iflcnlminfix  (4)     min DD ambiguities of NL
                          pos2-iflcnlconfirm (3)     epochs to confirm NL fix
                          pos2-iflcnlqfact   (3)     inflation of NL float std
                                                     for success rate
                          pos2-iflcnlpsucc   (0.999) min NL success rate
                                                     (0: no test)
                        note: the default gates are conservative. a smaller
                          pos2-iflcnlqfact gives more fixes but a higher risk
                          of wrong fixes, especially in short sessions. for
                          short baselines L1/L2 AR with pos1-ionoopt=brdc is
                          more suitable than iono-free

2026/12/22  HYFIX fork  fix: IFLC AR reliability gates:
                        - AR never fixed in backward processing (negative MW
                          arc length)
                        - MW arc counts tracked time, a data gap adds at most
                          one correlation time (pos2-iflcwltau, min 60 s)
                        - NL success rate was underestimated (order of
                          conditioning)
                        - NL confirmation kept if the reference satellite
                          changes, restarted if AR was skipped in an epoch
                        - erf() declared for builds with -ansi on glibc
                        - SBAS iono-free noise factor by L1/L5
                        fix: resetsysopts() resets the AR options pos2-iflc*,
                          pos2-partialar, pos2-parminamb and pos2-bie. keys
                          missing in a loaded configuration file are now set
                          to the default instead of the previous value. the
                          rtkrcv command line options -nopar and -nobie are
                          therefore overridden by the load command
                        fix: ant1/ant2-postype=rinexhead failed with "no
                          position in rinex header". marker name, antenna type
                          and antenna delta of the header are used again too

2026/12/24  HYFIX fork  add option pos2-combfix for combined solutions
                          (pos1-soltype=combined):
                        - any  (default): fix if the forward or the backward
                          solution is fixed. if only one is fixed it is output
                          without comparison to the other
                        - both: fix only if both are fixed and agree within
                          4-sigma, in all positioning modes including static.
                          other fixes are output as float (Q=2) with position
                          and std unchanged: use the Q flag to filter them
