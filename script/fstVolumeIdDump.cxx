// Run the REAL AgMLFstVolumeId::id() over every copy number of both FSTM
// layouts, with the layout chosen the way the class chooses it -- by whether a
// volume named FSTD is in gGeoManager.  StMessMgr is stubbed out (its include
// guard is predefined) so this links against plain ROOT.
#include <iostream>
#include <cstdio>
#define ClassStMessMgr
#define LOG_INFO std::cerr
#define endm std::endl
#include <TGeoManager.h>
#include <TGeoVolume.h>
#include <TGeoBBox.h>
#include <TGeoMaterial.h>
#include <TGeoMedium.h>
#include <AgMLFstVolumeId.h>

int main(int argc, char** argv) {
  const bool hier = (argc > 1 && argv[1][0] == 'H');
  new TGeoManager("g", "t");
  TGeoMaterial* m = new TGeoMaterial("air", 14, 7, 1e-3);
  TGeoMedium*   d = new TGeoMedium("std", 1, m);
  gGeoManager->MakeBox("FSTM", d, 1, 1, 1);
  if (hier) gGeoManager->MakeBox("FSTD", d, 1, 1, 1);   // only the hierarchical layouts build it
  AgMLFstVolumeId v;
  if (hier) {
    for (int disk = 4; disk <= 6; disk++)
      for (int c = 1; c <= 12; c++)
        for (int s = 1; s <= 3; s++) { int n[3] = {disk, c, s}; printf("H %d %d %d %d\n", disk, c, s, v.id(n)); }
  } else {
    for (int c = 1; c <= 108; c++) { int n[3] = {c, 0, 0}; printf("F %d %d\n", c, v.id(n)); }
  }
  return 0;
}
