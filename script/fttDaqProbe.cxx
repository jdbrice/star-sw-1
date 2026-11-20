// fttDaqProbe -- what is actually in the sTGC banks of a .daq file.
//
// Written to answer three questions that offline data cannot:
//
//   banks  Does any event carry the "raw" / "altro" bank in addition to the
//          "vmm" bank StFttRawHitMaker reads? rts_example.C's stgc_doer() offers
//          all three, so a non-zero-suppressed or time-series dump in a small
//          fraction of events would be the only place a per-strip ADC noise
//          sigma_n could be measured from. "raw" is SFS stgc/secNN/rbNN/adc and
//          "altro" is the same bytes decoded as TPX/ALTRO; "vmm" and "vmmraw"
//          are SFS stgc/secNN/rdoN/vmm_raw. Also prints vmm hits per event, so
//          a non-zero-suppressed dump hiding inside the vmm bank would show as
//          an occupancy outlier.
//
//   audit  Compare the number of 4-short VMM packets the block header implies
//          against the hits daq_stgc delivers, i.e. what offline receives.
//          Header layout from stgc_data_c::hdr_check(): 8 shorts of TEF header,
//          d[1] == 0xCCCC, version d[2], evt_type d[8] (0x4544 = EVENT), first
//          datum at d+13, trailer found by scanning back over 0xFEED to 0xFEEC,
//          less 2 shorts of stop marker. Two packets per block are skipped by
//          design (the trigger datum and the datum_ix==2 skip).
//
//   bits   Decode the packets here and classify them. Bit 12 of d[2] is read as
//          "threshold" by stgc_data_c::event() (the legacy version==0 branch,
//          where it would be the VMM threshold/neighbour flag) and as "crc_ok"
//          by event_0001(), which is the decoder actually used for versions
//          0x0001-0x000A -- and there a zero sets a "soft error" and returns 0,
//          which ends handle_vmm()'s while(stgc_d->event()) loop and discards
//          the REST of that block. This mode measures how often the bit is
//          clear, what the ADC of those packets looks like (a threshold flag
//          would select LOW ADC; an error flag need not), and where in the block
//          the first one sits, which is how much readout the abort costs.
//
// Packet layout, from event_0001():
//   dd = (d[0]<<16)|d[1];  feb_id = dd>>29   (7 = trigger datum)
//   vmm_id = (d[2]>>13)&7, bit12 = (d[2]>>12)&1, ch = (d[2]>>6)&0x3F
//   pdo = ((d[2]&0x3F)<<4) | ((d[3]>>12)&0xF)        [10 bits]
//
// Build (no cons: this is a standalone program against the RTS reader):
//   g++ -m64 -O2 -o fttDaqProbe script/fttDaqProbe.cxx \
//       -I$STAR/StRoot/RTS/include -I$STAR/StRoot/RTS/src \
//       $STAR/.$STAR_HOST_SYS/obj/StRoot/RTS/RTS.so \
//       -Wl,-rpath,$STAR/.$STAR_HOST_SYS/obj/StRoot/RTS
//
// Run:
//   ./fttDaqProbe banks|audit|bits <file.daq> [maxEvents]

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include <rtsLog.h>
#include <rtsSystems.h>
#include <DAQ_READER/daqReader.h>
#include <DAQ_READER/daq_det.h>
#include <DAQ_READER/daq_dta.h>
#include <DAQ_STGC/daq_stgc.h>

// ---------------------------------------------------------------- shared

// Find the data region of one (sector,rdo) block. Returns the packet count, or
// -1 if the block is not an EVENT block or the header does not check out.
static int blockData(daq_dta *dd, u_short **dataOut)
{
    int shorts = dd->ncontent / 2;
    u_short *d = (u_short *)dd->Void;
    if (shorts < 24) return -1;
    d += 8; shorts -= 8;                      // skip the TEF header
    if (d[1] != 0xCCCC) return -1;            // corrupt header
    if (d[8] != 0x4544) return -1;            // not an EVENT block
    u_short *last = d + shorts - 2;           // should be the last 0xFEED
    for (int i = 0; i < shorts; i++)
        if (last[-i] != 0xFEED) { last = d + shorts - 2 - i; break; }
    u_short *data = d + 13;                   // first datum
    int cou = (int)(last - data) - 2;         // less the 2-short stop marker
    if (cou % 4) return -1;
    cou /= 4;
    if (cou <= 0) return -1;
    *dataOut = data;
    return cou;
}

static daqReader *openFile(const char *fn) { return new daqReader((char *)fn); }

static int nextEvent(daqReader *rdr)          // 1 = got one, 0 = end
{
    for (;;) {
        char *ret = rdr->get(0, EVP_TYPE_ANY);
        if (ret) { if (rdr->status) continue; return 1; }
        if (rdr->status == EVP_STAT_OK)  continue;
        if (rdr->status == EVP_STAT_EVT) continue;
        return 0;                              // EOR or worse
    }
}

// ---------------------------------------------------------------- banks

static int doBanks(const char *fn, long maxEv)
{
    daqReader *rdr = openFile(fn);
    long nev = 0, nStgc = 0, nRaw = 0, nAltro = 0, nVmm = 0, nVmmRaw = 0, nBig = 0;
    double bRaw = 0, bVmmRaw = 0, hitSum = 0, hitSum2 = 0;
    long nAltroAdc = 0, hitMax = -1, hitMin = 1 << 30, hitMaxEv = -1;

    while (nextEvent(rdr)) {
        nev++;
        daq_det *det = rdr->det("stgc");
        if (!det) continue;

        daq_dta *dd = det->get("raw");
        int gotRaw = 0;
        while (dd && dd->iterate()) { gotRaw = 1; bRaw += dd->ncontent; }
        if (gotRaw) nRaw++;

        ((daq_stgc *)det)->xing_min = -65000;   // as rts_example's stgc_doer does
        ((daq_stgc *)det)->xing_max =  65000;
        dd = det->get("altro");
        int gotAltro = 0;
        while (dd && dd->iterate()) { gotAltro = 1; nAltroAdc += dd->ncontent; }
        if (gotAltro) nAltro++;

        dd = det->get("vmmraw");
        int gotVmmRaw = 0;
        while (dd && dd->iterate()) { gotVmmRaw = 1; bVmmRaw += dd->ncontent; }
        if (gotVmmRaw) nVmmRaw++;

        dd = det->get("vmm");
        int gotVmm = 0;
        long nhit = 0;
        while (dd && dd->iterate()) { gotVmm = 1; nhit += dd->ncontent; }
        if (gotVmm) nVmm++;

        hitSum += nhit; hitSum2 += (double)nhit * nhit;
        if (nhit > hitMax) { hitMax = nhit; hitMaxEv = nev; }
        if (nhit < hitMin) hitMin = nhit;
        if (nhit > 20000) { nBig++; printf("event %ld: %ld vmm hits\n", nev, nhit); }
        if (gotRaw || gotAltro || gotVmm || gotVmmRaw) nStgc++;
        if (gotRaw || gotAltro)
            printf("event %ld: raw=%d altro=%d vmm=%d vmmraw=%d\n", nev, gotRaw, gotAltro, gotVmm, gotVmmRaw);
        if (maxEv > 0 && nev >= maxEv) break;
    }

    printf("\nfttDaqProbe banks %s\n", fn);
    printf("  events read               : %ld\n", nev);
    printf("  events with any stgc bank : %ld\n", nStgc);
    printf("  with \"raw\"   (sec/rb/adc) : %ld   (%.0f bytes)\n", nRaw, bRaw);
    printf("  with \"altro\" (decoded)    : %ld   (%ld adc samples)\n", nAltro, nAltroAdc);
    printf("  with \"vmm\"                : %ld\n", nVmm);
    printf("  with \"vmmraw\"             : %ld   (%.0f bytes)\n", nVmmRaw, bVmmRaw);
    if (nev > 0) {
        double hm = hitSum / nev, hr = sqrt(hitSum2 / nev - hm * hm);
        printf("  vmm hits per event        : mean %.0f, rms %.0f, min %ld, max %ld (event %ld)\n",
               hm, hr, hitMin, hitMax, hitMaxEv);
        printf("  events above 20000 hits   : %ld\n", nBig);
    }
    return 0;
}

// ---------------------------------------------------------------- audit

static int doAudit(const char *fn, long maxEv)
{
    daqReader *rdr = openFile(fn);
    long nev = 0, nblk = 0;
    double pkt = 0, hits = 0;

    while (nextEvent(rdr)) {
        nev++;
        daq_det *det = rdr->det("stgc");
        if (!det) continue;

        daq_dta *dd = det->get("vmmraw");
        while (dd && dd->iterate()) {
            u_short *data = 0;
            int cou = blockData(dd, &data);
            if (cou < 0) continue;
            nblk++;
            pkt += cou;
        }
        dd = det->get("vmm");
        while (dd && dd->iterate()) hits += dd->ncontent;
        if (maxEv > 0 && nev >= maxEv) break;
    }

    printf("\nfttDaqProbe audit %s\n", fn);
    printf("  events                     : %ld\n", nev);
    printf("  EVENT blocks               : %ld\n", nblk);
    printf("  packets the headers imply  : %.0f  (%.1f per event)\n", pkt, pkt / (nev ? nev : 1));
    printf("  hits daq_stgc delivers     : %.0f  (%.1f per event)\n", hits, hits / (nev ? nev : 1));
    printf("  skipped by design          : %.0f  (2 per block)\n", 2.0 * nblk);
    printf("  unexplained                : %.0f  (%.2f%% of implied)\n",
           pkt - hits - 2.0 * nblk, pkt > 0 ? 100.0 * (pkt - hits - 2.0 * nblk) / pkt : 0);
    return 0;
}

// ---------------------------------------------------------------- bits

static double gAdc[2][1024];
static double gN[2];

static void quant(int b, const char *tag)
{
    if (gN[b] <= 0) { printf("    %-10s none\n", tag); return; }
    double run = 0, q01 = -1, q05 = -1, q50 = -1, q95 = -1, mean = 0;
    int lo = -1, hi = -1;
    for (int a = 0; a < 1024; a++) {
        mean += a * gAdc[b][a];
        if (gAdc[b][a] > 0) { if (lo < 0) lo = a; hi = a; }
    }
    mean /= gN[b];
    for (int a = 0; a < 1024; a++) {
        run += gAdc[b][a];
        double f = run / gN[b];
        if (q01 < 0 && f >= 0.01) q01 = a;
        if (q05 < 0 && f >= 0.05) q05 = a;
        if (q50 < 0 && f >= 0.50) q50 = a;
        if (q95 < 0 && f >= 0.95) q95 = a;
    }
    printf("    %-10s n %9.0f  ADC %d..%d  mean %6.1f  1%% %4.0f  5%% %4.0f  50%% %4.0f  95%% %4.0f\n",
           tag, gN[b], lo, hi, mean, q01, q05, q50, q95);
}

static int doBits(const char *fn, long maxEv)
{
    daqReader *rdr = openFile(fn);
    long nev = 0, nblk = 0;
    double pkt = 0, trig = 0, bad = 0, posSum = 0, nBlkZero = 0, lostTail = 0;
    double posHist[8];
    for (int i = 0; i < 8; i++) posHist[i] = 0;

    while (nextEvent(rdr)) {
        nev++;
        daq_det *det = rdr->det("stgc");
        if (!det) continue;
        daq_dta *dd = det->get("vmmraw");
        while (dd && dd->iterate()) {
            u_short *data = 0;
            int cou = blockData(dd, &data);
            if (cou < 0) continue;
            nblk++;
            int firstZero = -1;
            for (int ip = 0; ip < cou; ip++) {
                u_short *p = data + 4 * ip;
                u_int hi32 = ((u_int)p[0] << 16) | (u_int)p[1];
                int feb = hi32 >> 29;
                pkt++;
                if (feb == 7) { trig++; continue; }         // trigger datum
                int vmmId = (p[2] >> 13) & 0x7;
                int bit12 = (p[2] >> 12) & 1;
                int adc   = ((p[2] & 0x3F) << 4) | ((p[3] >> 12) & 0xF);
                if (feb > 5 || vmmId < 4) { bad++; continue; }
                gAdc[bit12][adc & 1023] += 1;
                gN[bit12] += 1;
                if (bit12 == 0 && firstZero < 0) firstZero = ip;
            }
            if (firstZero >= 0) {
                nBlkZero++;
                posSum += (double)firstZero / cou;
                lostTail += cou - firstZero;
                int bin = (int)(8.0 * firstZero / cou);
                if (bin > 7) bin = 7;
                posHist[bin] += 1;
            }
        }
        if (maxEv > 0 && nev >= maxEv) break;
    }

    printf("\nfttDaqProbe bits %s\n", fn);
    printf("  events %ld, EVENT blocks %ld, packets %.0f (%.1f per event)\n",
           nev, nblk, pkt, pkt / (nev ? nev : 1));
    printf("  trigger datums (feb_id==7): %.0f  (%.2f per block)\n", trig, trig / (nblk ? nblk : 1));
    printf("  corrupt feb/vmm id        : %.0f  (%.3f%%)\n", bad, pkt > 0 ? 100.0 * bad / pkt : 0);
    double tot = gN[0] + gN[1];
    printf("  bit 12 of d[2] -- \"crc_ok\" in event_0001(), \"threshold\" in event():\n");
    printf("    set   (1) : %.0f  (%.3f%%)\n", gN[1], tot > 0 ? 100.0 * gN[1] / tot : 0);
    printf("    clear (0) : %.0f  (%.3f%%)\n", gN[0], tot > 0 ? 100.0 * gN[0] / tot : 0);
    printf("  ADC spectrum by that bit (a threshold flag would select LOW ADC):\n");
    quant(1, "bit12 = 1");
    quant(0, "bit12 = 0");
    if (nBlkZero > 0) {
        printf("  blocks with a bit12==0 packet : %.0f of %ld (%.1f%%)\n",
               nBlkZero, nblk, 100.0 * nBlkZero / nblk);
        printf("  first one sits               : %.3f of the way through the block\n", posSum / nBlkZero);
        printf("  position, eighths of a block :");
        for (int i = 0; i < 8; i++) printf(" %.0f", posHist[i]);
        printf("\n  packets after it, i.e. lost  : %.0f  (%.2f%% of all packets)\n",
               lostTail, pkt > 0 ? 100.0 * lostTail / pkt : 0);
        printf("  (event_0001() returns 0 there, which ends handle_vmm()'s loop for the block)\n");
    }
    return 0;
}

// ---------------------------------------------------------------- main

int main(int argc, char *argv[])
{
    rtsLogOutput(RTS_LOG_STDERR);
    rtsLogLevel((char *)CRIT);
    if (argc < 3) {
        printf("usage: fttDaqProbe banks|audit|bits <file.daq> [maxEvents]\n");
        return 1;
    }
    const char *mode = argv[1];
    const char *fn   = argv[2];
    long maxEv = (argc > 3) ? atol(argv[3]) : 0;

    if      (strcmp(mode, "banks") == 0) return doBanks(fn, maxEv);
    else if (strcmp(mode, "audit") == 0) return doAudit(fn, maxEv);
    else if (strcmp(mode, "bits")  == 0) return doBits(fn, maxEv);
    printf("unknown mode \"%s\"\n", mode);
    return 1;
}
