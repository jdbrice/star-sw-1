# Check that g2t_fst_volume_id and AgMLFstVolumeId mean the SAME thing on both
# FSTM layouts.  Two independent parts:
#
#  1. the closed-form normalisations put into pams/sim/g2t/g2t_volume_id.g,
#     checked against the alphaz values the XML actually places each wedge at;
#  2. the ids the REAL C++ decoder prints, cross-checked physical sensor by
#     physical sensor.  For part 2, first build and run the dump:
#
#     T=$HOME/fcstrk13/star-sw      # or wherever StGeant4Maker lives
#     g++ -O2 -m64 -std=c++0x -I$T -I$T/StRoot/StGeant4Maker \
#         -I$STAR/.$STAR_HOST_SYS/include -I$ROOTSYS/include \
#         script/fstVolumeIdDump.cxx -o /tmp/fstVolumeIdDump \
#         -L$ROOTSYS/lib -lCore -lGeom -lRIO -lMathCore -lThread -lCint
#     /tmp/fstVolumeIdDump H > g4_hier.txt
#     /tmp/fstVolumeIdDump F > g4_flat.txt
#     python3 script/fstVolumeIdCheck.py
#
# Result 2026-11-28: 0 of 72 formula mismatches, and 0 of 108 physical sensors
# disagree between the two layouts.  A. Ogawa + Claude.
import os, sys

# Derive the phi sector of every FST sensor from the XML placements, then check
# the two closed-form normalisations proposed for g2t_fst_volume_id.
#
# FstmGeo / FstmGeoS  (FSTG 1.0 / 1.1), hierarchical HALL/.../FSTM/FSTD/FSTW/FTUS
#   FSTD in FSTM: ncopy 4 (no rot), ncopy 5 (alphaz=30), ncopy 6 (no rot)
#   FSTW in FSTD: loop1 iwedge 0..5 -> copies 1..6  alphaz = 15+30*2*iwedge
#                 loop2 iwedge 0..5 -> copies 7..12 alphaz = 15+30*(2*iwedge+1)
# FstmGeoM / FstmGeoSM (FSTG 1.2 / 1.3), flat HALL/.../FSTM/FTUS
#   FTUS in FSTM: ncopy = s + 3*iwedgem + 36*idisk, s=1,2,3
#                 alphaz = wedge_zrot = 75 - 30*iwedgem
def sect(phi):                       # sector = floor(phi/30), 0-based
    return int(round((phi % 360) // 30))

hier = {}                            # (diskdigit, fstw_copy) -> sector
for d, drot in ((4,0),(5,30),(6,0)):
    for iw in range(6):
        hier[(d, 1+iw)] = sect(15+30*2*iw      + drot)
        hier[(d, 7+iw)] = sect(15+30*(2*iw+1)  + drot)

flat = {}                            # (diskdigit, gwedge) -> sector
for idisk in range(3):
    for iwm in range(12):
        flat[(idisk+4, iwm+1)] = sect(75.0-30.0*iwm)

# --- the proposed closed forms, exactly as they will read in Fortran ----------
def norm_hier(disk, wedge):
    k = 2*(wedge-1) if wedge <= 6 else 2*(wedge-7)+1
    if disk == 5: k += 1
    return k % 12
def norm_flat(disk, wedge):
    return (3 - wedge + 12) % 12

bad = 0
for (d,w),s in sorted(hier.items()):
    if norm_hier(d,w) != s:
        bad += 1; print("HIER MISMATCH disk %d copy %2d: xml %2d formula %2d"%(d,w,s,norm_hier(d,w)))
for (d,w),s in sorted(flat.items()):
    if norm_flat(d,w) != s:
        bad += 1; print("FLAT MISMATCH disk %d gw %2d: xml %2d formula %2d"%(d,w,s,norm_flat(d,w)))
print("mismatches: %d of %d" % (bad, len(hier)+len(flat)))

# --- does the SET of sectors come out complete on every disk? ----------------
for d in (4,5,6):
    hs = sorted(hier[(d,w)] for w in range(1,13))
    fs = sorted(flat[(d,w)] for w in range(1,13))
    print("disk %d  hier sectors %s  complete=%s | flat %s complete=%s"
          % (d, hs==list(range(12)) and "0-11" or hs, hs==list(range(12)),
                fs==list(range(12)) and "0-11" or fs, fs==list(range(12))))

# --- the table that goes in the commit message -------------------------------
print()
print(" FSTG < 1.2 (FstmGeo, FstmGeoS)                FSTG >= 1.2 (FstmGeoM/SM)")
print(" disk FSTW  phi  sector  NEW wedge digit       gw  phi sector NEW digit")
for d in (4,5,6):
    for w in range(1,13):
        s = hier[(d,w)]
        phi = 15+30*s
        f = flat[(d,w)]; fphi = 15+30*f
        print("  %d   %2d   %3d    %2d      %2d            |  %2d  %3d   %2d     %2d"
              % (d, w, phi, s, s+1, w, fphi, f, f+1))
# Independent check of the ids the real C++ decoder printed:
#   for every PHYSICAL sensor -- (disk, phi sector, inner/outer1/outer2) derived
#   from the XML alphaz values, not from any code under test -- the two layouts
#   must hand back the SAME volume_id.
def sect(phi): return int((phi % 360)//30)

hier_sector = {}
for d,drot in ((4,0),(5,30),(6,0)):
    for iw in range(6):
        hier_sector[(d,1+iw)] = sect(15+30*2*iw + drot)
        hier_sector[(d,7+iw)] = sect(15+30*(2*iw+1) + drot)
flat_sector = {}
for idisk in range(3):
    for iwm in range(12):
        flat_sector[(idisk+4, iwm+1)] = sect(75.0-30.0*iwm)

ROLE_H = {1:'outer1', 2:'outer2', 3:'inner'}   # FTUS copy order inside FSTW, FstmGeo.xml:1089-1091
ROLE_F = {0:'inner', 1:'outer1', 2:'outer2'}   # flat ncopy order, FstmGeoM.xml:884-900

if not (os.path.exists('g4_hier.txt') and os.path.exists('g4_flat.txt')):
    print('\npart 2 skipped: g4_hier.txt / g4_flat.txt not here -- see the header')
    sys.exit(0)

H = {}
for line in open('g4_hier.txt'):
    _,d,c,s,vid = line.split(); d,c,s,vid = int(d),int(c),int(s),int(vid)
    H[(d, hier_sector[(d,c)], ROLE_H[s])] = vid
F = {}
for line in open('g4_flat.txt'):
    _,n,vid = line.split(); n,vid = int(n),int(vid)
    disk = (n-1)//36 + 4
    iwm  = ((n-1)//3) % 12
    F[(disk, flat_sector[(disk,iwm+1)], ROLE_F[(n-1)%3])] = vid

print("hierarchical cells %d, flat cells %d, unique ids %d / %d"
      % (len(H), len(F), len(set(H.values())), len(set(F.values()))))
bad = [k for k in sorted(H) if H[k] != F.get(k)]
for k in bad[:10]: print("MISMATCH", k, H[k], F.get(k))
print("disagreements: %d of %d physical sensors" % (len(bad), len(H)))

# and the id must decode back to the sector it came from
wrong = [(k,v) for k,v in H.items() if (v%1000)//10 != k[1]+1 or v//1000 != k[0]]
print("ids whose digits do not match (disk, sector+1): %d" % len(wrong))
SROLE = {1:'inner', 2:'outer1', 3:'outer2'}
wrole = [(k,v) for k,v in H.items() if SROLE[v%10] != k[2]]
print("ids whose sensor digit does not match the role: %d" % len(wrole))
print()
print("sample, disk 2 (digit 5), inner sensor:")
for s in range(12):
    print("  sector %2d -> id %d   (hier FSTW copy %s, flat FTUS copy %s)"
          % (s, H[(5,s,'inner')],
             [c for c in range(1,13) if hier_sector[(5,c)]==s][0],
             [n for n in range(37,73) if flat_sector[(5,((n-1)//3)%12+1)]==s and (n-1)%3==0][0]))
