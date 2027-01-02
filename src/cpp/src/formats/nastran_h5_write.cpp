//  ██████   ██████ ██████████  █████████  █████   █████ █████    ███████
// ░░██████ ██████ ░░███░░░░░█ ███░░░░░███░░███   ░░███ ░░███   ███░░░░░███      ███         ███
//  ░███░█████░███  ░███  █ ░ ░███    ░░░  ░███    ░███  ░███  ███     ░░███    ░███        ░███
//  ░███░░███ ░███  ░██████   ░░█████████  ░███████████  ░███ ░███      ░███ ███████████ ███████████
//  ░███ ░░░  ░███  ░███░░█    ░░░░░░░░███ ░███░░░░░███  ░███ ░███      ░███░░░░░███░░░ ░░░░░███░░░
//  ░███      ░███  ░███ ░   █ ███    ░███ ░███    ░███  ░███ ░░███     ███     ░███        ░███
//  █████     █████ ██████████░░█████████  █████   █████ █████ ░░░███████░      ░░░         ░░░
// ░░░░░     ░░░░░ ░░░░░░░░░░  ░░░░░░░░░  ░░░░░   ░░░░░ ░░░░░    ░░░░░░░
//
//
//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE
//
//  Main authors:    Vicente Mataix Ferrandiz
//
//

#ifdef MESHIOPLUSPLUS_HAS_HDF5

// System includes
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <initializer_list>
#include <map>
#include <set>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// Project includes
#include "nastran_h5_internal.hpp"
#include "../detail/nastran_write_common.hpp"
#include "../detail/typed_view.hpp"
#include "meshioplusplus/detail/hdf5_util.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/ndarray.hpp"

namespace meshioplusplus::detail::nh5_detail {

[[noreturn]] void nh5w_fail(const std::string& rMessage) {
    throw WriteError("Nastran HDF5: " + rMessage);
}

namespace {

/// MSC's table column sets, frozen from the fixtures (`tools/gen_nastran_h5_schema.py`): the
/// path below `/NASTRAN` and the columns as `NAME:i8`, `f8`, `S4` or `S8`, with `[n]` for an
/// array of `n`.
struct Nh5wSchemaEntry {
    const char* mPath;
    const char* mColumns;
};
// BEGIN GENERATED SCHEMA (tools/gen_nastran_h5_schema.py)
constexpr Nh5wSchemaEntry kNh5wSchema[] = {
    {"INPUT/ELEMENT/CBAR",
     "EID:i8 PID:i8 GA:i8 GB:i8 FLAG:i8 X1:f8 X2:f8 X3:f8 GO:i8 PA:i8 PB:i8 W1A:f8 W2A:f8 W3A:f8 "
     "W1B:f8 W2B:f8 W3B:f8 DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CBEAM",
     "EID:i8 PID:i8 GA:i8 GB:i8 SA:i8 SB:i8 X:f8[3] G0:i8 F:i8 PA:i8 PB:i8 WA:f8[3] WB:f8[3] "
     "DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CDAMP1", "EID:i8 PID:i8 G1:i8 G2:i8 C1:i8 C2:i8 DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CDAMP2", "EID:i8 B:f8 G1:i8 G2:i8 C1:i8 C2:i8 DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CDAMP3", "EID:i8 PID:i8 S1:i8 S2:i8 DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CDAMP4", "EID:i8 B:f8 S1:i8 S2:i8 DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CELAS1", "EID:i8 PID:i8 G1:i8 G2:i8 C1:i8 C2:i8 DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CELAS2", "EID:i8 K:f8 G1:i8 G2:i8 C1:i8 C2:i8 GE:f8 S:f8 DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CELAS3", "EID:i8 PID:i8 S1:i8 S2:i8 DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CELAS4", "EID:i8 K:f8 S1:i8 S2:i8 DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CHBDYE",
     "EID:i8 EID2:i8 SIDE:i8 IVIEWF:i8 IVIEWB:i8 RADMIDF:i8 RADMIDB:i8 DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CHEXA", "EID:i8 PID:i8 G:i8[20] DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CONM2",
     "EID:i8 G:i8 CID:i8 M:f8 X1:f8 X2:f8 X3:f8 I1:f8 I2:f8[2] I3:f8[3] DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CONROD", "EID:i8 G1:i8 G2:i8 MID:i8 A:f8 J:f8 C:f8 NSM:f8 DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CPENTA", "EID:i8 PID:i8 G:i8[15] DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CQUAD4",
     "EID:i8 PID:i8 G:i8[4] THETA:f8 ZOFFS:f8 TFLAG:i8 T:f8[4] MCID:i8 DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CQUAD8",
     "EID:i8 PID:i8 G:i8[8] T:f8[4] THETA:f8 ZOFFS:f8 TFLAG:i8 MCID:i8 DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CQUADR",
     "EID:i8 PID:i8 G:i8[4] THETA:f8 ZOFFS:f8 TFLAG:i8 T:f8[4] MCID:i8 DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CROD", "EID:i8 PID:i8 G:i8[2] DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CSHEAR", "EID:i8 PID:i8 G:i8[4] DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CTETRA", "EID:i8 PID:i8 G:i8[10] DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CTRIA3",
     "EID:i8 PID:i8 G:i8[3] THETA:f8 ZOFFS:f8 TFLAG:i8 T:f8[3] MCID:i8 DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CTRIA6",
     "EID:i8 PID:i8 G:i8[6] THETA:f8 ZOFFS:f8 T:f8[3] TFLAG:i8 MCID:i8 DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CTRIAR",
     "EID:i8 PID:i8 G:i8[3] THETA:f8 ZOFFS:f8 TFLAG:i8 T:f8[3] MCID:i8 DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CTUBE", "EID:i8 PID:i8 G:i8[2] DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/CVISC", "EID:i8 PID:i8 G:i8[2] DOMAIN_ID:i8"},
    {"INPUT/ELEMENT/PLOTEL", "EID:i8 G:i8[2] DOMAIN_ID:i8"},
    {"INPUT/MATERIAL/MAT1",
     "MID:i8 E:f8 G:f8 NU:f8 RHO:f8 A:f8 TREF:f8 GE:f8 ST:f8 SC:f8 SS:f8 MCSID:i8 DOMAIN_ID:i8"},
    {"INPUT/MATERIAL/MAT2",
     "MID:i8 G11:f8 G12:f8 G13:f8 G22:f8 G23:f8 G33:f8 RHO:f8 A1:f8 A2:f8 A12:f8 TREF:f8 GE:f8 "
     "ST:f8 SC:f8 SS:f8 MCSID:i8 DOMAIN_ID:i8"},
    {"INPUT/MATERIAL/MAT4",
     "MID:i8 K:f8 CP:f8 RHO:f8 H:f8 MU:f8 HGEN:f8 REFENTH:f8 TCH:f8 TDELTA:f8 QLAT:f8 "
     "DOMAIN_ID:i8"},
    {"INPUT/PROPERTY/PBAR",
     "PID:i8 MID:i8 A:f8 I1:f8 I2:f8 J:f8 NSM:f8 FE:f8 C1:f8 C2:f8 D1:f8 D2:f8 E1:f8 E2:f8 F1:f8 "
     "F2:f8 K1:f8 K2:f8 I12:f8 DOMAIN_ID:i8"},
    {"INPUT/PROPERTY/PBEAM",
     "PID:i8 MID:i8 NSEGS:i8 CCF:i8 CWELD:i8 SO:f8[11] XXB:f8[11] A:f8[11] I1:f8[11] I2:f8[11] "
     "I12:f8[11] J:f8[11] NSM:f8[11] C1:f8[11] C2:f8[11] D1:f8[11] D2:f8[11] E1:f8[11] E2:f8[11] "
     "F1:f8[11] F2:f8[11] K1:f8 K2:f8 S1:f8 S2:f8 NSIA:f8 NSIB:f8 CWA:f8 CWB:f8 M1A:f8 M2A:f8 "
     "M1B:f8 M2B:f8 N1A:f8 N2A:f8 N1B:f8 N2B:f8 DOMAIN_ID:i8"},
    {"INPUT/PROPERTY/PBEND",
     "PID:i8 MID:i8 A:f8 I1:f8 I2:f8 J:f8 FSI:i8 RM:f8 T:f8 P:f8 RB:f8 THETAB:f8 C1:f8 C2:f8 D1:f8 "
     "D2:f8 E1:f8 E2:f8 F1:f8 F2:f8 K1:f8 K2:f8 NSM:f8 RC:f8 ZC:f8 DELTAN:i8 DOMAIN_ID:i8"},
    {"INPUT/PROPERTY/PBUSH1D",
     "PID:i8 K:f8 C:f8 M:f8 ALPHA:f8 SA:f8 EA:f8 TYPEA:i8 CVT:f8 CVC:f8 EXPVT:f8 EXPVC:f8 IDTSU:i8 "
     "IDTCU:i8 IDTSUD:i8 IDCSUD:i8 TYPES:i8 IDTS:i8 IDCS:i8 IDTDU1:i8 IDCDU1:i8 TYPED:i8 IDTD1:i8 "
     "IDTD2:i8 IDTDV1:i8 IDCDV1:i8 TYPEG:i8 IDTG:i8 IDCG:i8 IDTDU2:i8 IDCDU2:i8 IDTDV2:i8 "
     "IDCDV2:i8 TYPEF:i8 IDTF:i8 IDCF:i8 UT:f8 UC:f8 DOMAIN_ID:i8"},
    {"INPUT/PROPERTY/PCOMP/IDENTITY",
     "PID:i8 NPLIES:i8 Z0:f8 NSM:f8 SB:f8 FT:i8 TREF:f8 GE:f8 PLY_POS:i8 PLY_LEN:i8 DOMAIN_ID:i8"},
    {"INPUT/PROPERTY/PCOMP/PLY", "MID:i8 T:f8 THETA:f8 SOUT:i8"},
    {"INPUT/PROPERTY/PCONV",
     "PID:i8 MID:i8 FORM:i8 EXPF:f8 FTYPE:i8 HCF1:f8 HCF2:f8 HCF3:f8 HCF4:f8 HCF5:f8 HCF6:f8 "
     "HCF7:f8 HCF8:f8 TID:i8 CHLEN:f8 GIDIN:i8 CE:i8 E:f8[3] DOMAIN_ID:i8"},
    {"INPUT/PROPERTY/PDAMP", "PID:i8 B:f8 DOMAIN_ID:i8"},
    {"INPUT/PROPERTY/PELAS", "PID:i8 K:f8 GE:f8 S:f8 DOMAIN_ID:i8"},
    {"INPUT/PROPERTY/PELAST", "PID:i8 TKID:i8 TGEID:i8 TKNID:i8 DOMAIN_ID:i8"},
    {"INPUT/PROPERTY/PROD", "PID:i8 MID:i8 A:f8 J:f8 C:f8 NSM:f8 DOMAIN_ID:i8"},
    {"INPUT/PROPERTY/PSHEAR", "PID:i8 MID:i8 T:f8 NSM:f8 F1:f8 F2:f8 DOMAIN_ID:i8"},
    {"INPUT/PROPERTY/PSHELL",
     "PID:i8 MID1:i8 T:f8 MID2:i8 BK:f8 MID3:i8 TS:f8 NSM:f8 Z1:f8 Z2:f8 MID4:i8 DOMAIN_ID:i8"},
    {"INPUT/PROPERTY/PSOLID",
     "PID:i8 MID:i8 CORDM:i8 IN:i8 STRESS:i8 ISOP:i8 FCTN:S4 DOMAIN_ID:i8"},
    {"INPUT/PROPERTY/PTUBE", "PID:i8 MID:i8 OD:f8 T:f8 NSM:f8 DOMAIN_ID:i8"},
    {"INPUT/PROPERTY/PVISC", "PID:i8 CE:f8 CR:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/BAR",
     "EID:i8 BM1A:f8 BM2A:f8 BM1B:f8 BM2B:f8 TS1:f8 TS2:f8 AF:f8 TRQ:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/BARS",
     "EID:i8 SD:f8 BM1:f8 BM2:f8 TS1:f8 TS2:f8 AF:f8 TRQ:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/BAR_CPLX",
     "EID:i8 BM1AR:f8 BM2AR:f8 BM1BR:f8 BM2BR:f8 TS1R:f8 TS2R:f8 AFR:f8 TRQR:f8 BM1AI:f8 BM2AI:f8 "
     "BM1BI:f8 BM2BI:f8 TS1I:f8 TS2I:f8 AFI:f8 TRQI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/BEAM",
     "EID:i8 GRID:i8[11] SD:f8[11] BM1:f8[11] BM2:f8[11] TS1:f8[11] TS2:f8[11] AF:f8[11] "
     "TTRQ:f8[11] WTRQ:f8[11] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/BEAM_CPLX",
     "EID:i8 GRID:i8[11] SD:f8[11] BM1R:f8[11] BM2R:f8[11] TS1R:f8[11] TS2R:f8[11] AFR:f8[11] "
     "TTRQR:f8[11] WTRQR:f8[11] BM1I:f8[11] BM2I:f8[11] TS1I:f8[11] TS2I:f8[11] AFI:f8[11] "
     "TTRQI:f8[11] WTRQI:f8[11] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/CONROD", "EID:i8 AF:f8 TRQ:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/CONROD_CPLX",
     "EID:i8 AFR:f8 AFI:f8 TRQR:f8 TRQI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/DAMP1_CPLX", "EID:i8 FR:f8 FI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/DAMP2_CPLX", "EID:i8 FR:f8 FI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/DAMP3_CPLX", "EID:i8 FR:f8 FI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/DAMP4_CPLX", "EID:i8 FR:f8 FI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/ELAS1", "EID:i8 F:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/ELAS1_CPLX", "EID:i8 FR:f8 FI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/ELAS2", "EID:i8 F:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/ELAS2_CPLX", "EID:i8 FR:f8 FI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/ELAS3", "EID:i8 F:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/ELAS3_CPLX", "EID:i8 FR:f8 FI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/ELAS4", "EID:i8 F:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/ELAS4_CPLX", "EID:i8 FR:f8 FI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/GRAD_FLUX",
     "EID:i8 XGRAD:f8 YGRAD:f8 ZGRAD:f8 XFLUX:f8 YFLUX:f8 ZFLUX:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/HBDYE",
     "EID:i8 FAPPLIED:f8 FREECONV:f8 FORCECON:f8 FRAD:f8 FTOTAL:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/QUAD4_CN",
     "EID:i8 TERM:S4 GRID:i8[5] MX:f8[5] MY:f8[5] MXY:f8[5] BMX:f8[5] BMY:f8[5] BMXY:f8[5] "
     "TX:f8[5] TY:f8[5] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/QUAD4_CN_CPLX",
     "EID:i8 TERM:S4 GRID:i8[5] MXR:f8[5] MYR:f8[5] MXYR:f8[5] BMXR:f8[5] BMYR:f8[5] BMXYR:f8[5] "
     "TXR:f8[5] TYR:f8[5] MXI:f8[5] MYI:f8[5] MXYI:f8[5] BMXI:f8[5] BMYI:f8[5] BMXYI:f8[5] "
     "TXI:f8[5] TYI:f8[5] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/QUAD8",
     "EID:i8 TERM:S4 GRID:i8[5] MX:f8[5] MY:f8[5] MXY:f8[5] BMX:f8[5] BMY:f8[5] BMXY:f8[5] "
     "TX:f8[5] TY:f8[5] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/QUAD8_CPLX",
     "EID:i8 TERM:S4 GRID:i8[5] MXR:f8[5] MYR:f8[5] MXYR:f8[5] BMXR:f8[5] BMYR:f8[5] BMXYR:f8[5] "
     "TXR:f8[5] TYR:f8[5] MXI:f8[5] MYI:f8[5] MXYI:f8[5] BMXI:f8[5] BMYI:f8[5] BMXYI:f8[5] "
     "TXI:f8[5] TYI:f8[5] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/QUADR",
     "EID:i8 TERM:S4 GRID:i8[5] MX:f8[5] MY:f8[5] MXY:f8[5] BMX:f8[5] BMY:f8[5] BMXY:f8[5] "
     "TX:f8[5] TY:f8[5] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/QUADR_CPLX",
     "EID:i8 TERM:S4 GRID:i8[5] MXR:f8[5] MYR:f8[5] MXYR:f8[5] BMXR:f8[5] BMYR:f8[5] BMXYR:f8[5] "
     "TXR:f8[5] TYR:f8[5] MXI:f8[5] MYI:f8[5] MXYI:f8[5] BMXI:f8[5] BMYI:f8[5] BMXYI:f8[5] "
     "TXI:f8[5] TYI:f8[5] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/ROD", "EID:i8 AF:f8 TRQ:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/ROD_CPLX",
     "EID:i8 AFR:f8 AFI:f8 TRQR:f8 TRQI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/SHEAR",
     "EID:i8 F41:f8 F21:f8 F12:f8 F32:f8 F23:f8 F43:f8 F34:f8 F14:f8 KF1:f8 S12:f8 KF2:f8 S23:f8 "
     "KF3:f8 S34:f8 KF4:f8 S41:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/SHEAR_CPLX",
     "EID:i8 F41R:f8 F21R:f8 F12R:f8 F32R:f8 F23R:f8 F43R:f8 F34R:f8 F14R:f8 KF1R:f8 S12R:f8 "
     "KF2R:f8 S23R:f8 KF3R:f8 S34R:f8 KF4R:f8 S41R:f8 F41I:f8 F21I:f8 F12I:f8 F32I:f8 F23I:f8 "
     "F43I:f8 F34I:f8 F14I:f8 KF1I:f8 S12I:f8 KF2I:f8 S23I:f8 KF3I:f8 S34I:f8 KF4I:f8 S41I:f8 "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/TRIA3",
     "EID:i8 MX:f8 MY:f8 MXY:f8 BMX:f8 BMY:f8 BMXY:f8 TX:f8 TY:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/TRIA3_CPLX",
     "EID:i8 MXR:f8 MYR:f8 MXYR:f8 BMXR:f8 BMYR:f8 BMXYR:f8 TXR:f8 TYR:f8 MXI:f8 MYI:f8 MXYI:f8 "
     "BMXI:f8 BMYI:f8 BMXYI:f8 TXI:f8 TYI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/TRIA6",
     "EID:i8 TERM:S4 GRID:i8[4] MX:f8[4] MY:f8[4] MXY:f8[4] BMX:f8[4] BMY:f8[4] BMXY:f8[4] "
     "TX:f8[4] TY:f8[4] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/TRIA6_CPLX",
     "EID:i8 TERM:S4 GRID:i8[4] MXR:f8[4] MYR:f8[4] MXYR:f8[4] BMXR:f8[4] BMYR:f8[4] BMXYR:f8[4] "
     "TXR:f8[4] TYR:f8[4] MXI:f8[4] MYI:f8[4] MXYI:f8[4] BMXI:f8[4] BMYI:f8[4] BMXYI:f8[4] "
     "TXI:f8[4] TYI:f8[4] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/TRIAR",
     "EID:i8 TERM:S4 GRID:i8[4] MX:f8[4] MY:f8[4] MXY:f8[4] BMX:f8[4] BMY:f8[4] BMXY:f8[4] "
     "TX:f8[4] TY:f8[4] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/TRIAR_CPLX",
     "EID:i8 TERM:S4 GRID:i8[4] MXR:f8[4] MYR:f8[4] MXYR:f8[4] BMXR:f8[4] BMYR:f8[4] BMXYR:f8[4] "
     "TXR:f8[4] TYR:f8[4] MXI:f8[4] MYI:f8[4] MXYI:f8[4] BMXI:f8[4] BMYI:f8[4] BMXYI:f8[4] "
     "TXI:f8[4] TYI:f8[4] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/TUBE", "EID:i8 AF:f8 TRQ:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/TUBE_CPLX",
     "EID:i8 AFR:f8 AFI:f8 TRQR:f8 TRQI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ELEMENT_FORCE/VISC_CPLX",
     "EID:i8 AFR:f8 AFI:f8 TRQR:f8 TRQI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/ENERGY/IDENT",
     "IDENT:i8 ELNAME:S8 ETOTAL:f8 CVALRES:i8 ESUBT:f8 ETOTPOS:f8 ETOTNEG:f8"},
    {"RESULT/ELEMENTAL/ENERGY/STRAIN_ELEM", "ID:i8 ENERGY:f8 PCT:f8 DEN:f8 IDENT:i8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/BAR",
     "EID:i8 X1A:f8 X2A:f8 X3A:f8 X4A:f8 AX:f8 MAXA:f8 MINA:f8 MST:f8 X1B:f8 X2B:f8 X3B:f8 X4B:f8 "
     "MAXB:f8 MINB:f8 MSC:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/BARS",
     "EID:i8 SD:f8 XC:f8 XD:f8 XE:f8 XF:f8 AX:f8 MAX:f8 MIN:f8 MS:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/BAR_CPLX",
     "EID:i8 X1AR:f8 X2AR:f8 X3AR:f8 X4AR:f8 AXR:f8 X1AI:f8 X2AI:f8 X3AI:f8 X4AI:f8 AXI:f8 X1BR:f8 "
     "X2BR:f8 X3BR:f8 X4BR:f8 X1BI:f8 X2BI:f8 X3BI:f8 X4BI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/BEAM",
     "EID:i8 GRID:i8[11] SD:f8[11] XC:f8[11] XD:f8[11] XE:f8[11] XF:f8[11] MAX:f8[11] MIN:f8[11] "
     "MST:f8[11] MSC:f8[11] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/BEAM_CPLX",
     "EID:i8 GRID:i8[11] SD:f8[11] XCR:f8[11] XDR:f8[11] XER:f8[11] XFR:f8[11] XCI:f8[11] "
     "XDI:f8[11] XEI:f8[11] XFI:f8[11] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/CONROD", "EID:i8 A:f8 MSA:f8 T:f8 MST:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/CONROD_CPLX", "EID:i8 AR:f8 AI:f8 TR:f8 TI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/ELAS1", "EID:i8 S:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/ELAS1_CPLX", "EID:i8 SR:f8 SI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/ELAS2", "EID:i8 S:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/ELAS2_CPLX", "EID:i8 SR:f8 SI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/ELAS3", "EID:i8 S:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/ELAS3_CPLX", "EID:i8 SR:f8 SI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/HEXA",
     "EID:i8 CID:i8 CTYPE:S4 NODEF:i8 GRID:i8[9] X:f8[9] Y:f8[9] Z:f8[9] TXY:f8[9] TYZ:f8[9] "
     "TZX:f8[9] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/HEXA_CPLX",
     "EID:i8 CID:i8 CTYPE:S4 NODEF:i8 GRID:i8[9] XR:f8[9] YR:f8[9] ZR:f8[9] TXYR:f8[9] TYZR:f8[9] "
     "TZXR:f8[9] XI:f8[9] YI:f8[9] ZI:f8[9] TXYI:f8[9] TYZI:f8[9] TZXI:f8[9] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/PENTA",
     "EID:i8 CID:i8 CTYPE:S4 NODEF:i8 GRID:i8[7] X:f8[7] Y:f8[7] Z:f8[7] TXY:f8[7] TYZ:f8[7] "
     "TZX:f8[7] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/PENTA_CPLX",
     "EID:i8 CID:i8 CTYPE:S4 NODEF:i8 GRID:i8[7] XR:f8[7] YR:f8[7] ZR:f8[7] TXYR:f8[7] TYZR:f8[7] "
     "TZXR:f8[7] XI:f8[7] YI:f8[7] ZI:f8[7] TXYI:f8[7] TYZI:f8[7] TZXI:f8[7] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/QUAD4_COMP",
     "EID:i8 PLY:i8 X1:f8 Y1:f8 T1:f8 L1:f8 L2:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/QUAD4_COMP_CPLX",
     "EID:i8 PLY:i8 X1R:f8 Y1R:f8 T1R:f8 L1R:f8 L2R:f8 X1I:f8 Y1I:f8 T1I:f8 L1I:f8 L2I:f8 "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/QUAD8",
     "EID:i8 TERM:S4 GRID:i8[5] FD1:f8[5] X1:f8[5] Y1:f8[5] TXY1:f8[5] FD2:f8[5] X2:f8[5] Y2:f8[5] "
     "TXY2:f8[5] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/QUAD8_CPLX",
     "EID:i8 TERM:S4 GRID:i8[5] FD1:f8[5] X1R:f8[5] X1I:f8[5] Y1R:f8[5] Y1I:f8[5] TXY1R:f8[5] "
     "TXY1I:f8[5] FD2:f8[5] X2R:f8[5] X2I:f8[5] Y2R:f8[5] Y2I:f8[5] TXY2R:f8[5] TXY2I:f8[5] "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/QUADR_COMP",
     "EID:i8 PLY:i8 X1:f8 Y1:f8 T1:f8 L1:f8 L2:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/QUADR_COMP_CPLX",
     "EID:i8 PLY:i8 X1R:f8 Y1R:f8 T1R:f8 L1R:f8 L2R:f8 X1I:f8 Y1I:f8 T1I:f8 L1I:f8 L2I:f8 "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/QUADR_CPLX",
     "EID:i8 TERM:S4 GRID:i8[5] FD1:f8[5] X1R:f8[5] X1I:f8[5] Y1R:f8[5] Y1I:f8[5] TXY1R:f8[5] "
     "TXY1I:f8[5] FD2:f8[5] X2R:f8[5] X2I:f8[5] Y2R:f8[5] Y2I:f8[5] TXY2R:f8[5] TXY2I:f8[5] "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/QUAD_CN",
     "EID:i8 TERM:S4 GRID:i8[5] FD1:f8[5] X1:f8[5] Y1:f8[5] TXY1:f8[5] FD2:f8[5] X2:f8[5] Y2:f8[5] "
     "TXY2:f8[5] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/QUAD_CN_CPLX",
     "EID:i8 TERM:S4 GRID:i8[5] FD1:f8[5] X1R:f8[5] X1I:f8[5] Y1R:f8[5] Y1I:f8[5] TXY1R:f8[5] "
     "TXY1I:f8[5] FD2:f8[5] X2R:f8[5] X2I:f8[5] Y2R:f8[5] Y2I:f8[5] TXY2R:f8[5] TXY2I:f8[5] "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/ROD", "EID:i8 A:f8 MSA:f8 T:f8 MST:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/ROD_CPLX", "EID:i8 AR:f8 AI:f8 TR:f8 TI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/TETRA",
     "EID:i8 CID:i8 CTYPE:S4 NODEF:i8 GRID:i8[5] X:f8[5] Y:f8[5] Z:f8[5] TXY:f8[5] TYZ:f8[5] "
     "TZX:f8[5] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/TETRA_CPLX",
     "EID:i8 CID:i8 CTYPE:S4 NODEF:i8 GRID:i8[5] XR:f8[5] YR:f8[5] ZR:f8[5] TXYR:f8[5] TYZR:f8[5] "
     "TZXR:f8[5] XI:f8[5] YI:f8[5] ZI:f8[5] TXYI:f8[5] TYZI:f8[5] TZXI:f8[5] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/TRIA3",
     "EID:i8 FD1:f8 X1:f8 Y1:f8 TXY1:f8 FD2:f8 X2:f8 Y2:f8 TXY2:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/TRIA3_COMP",
     "EID:i8 PLY:i8 X1:f8 Y1:f8 T1:f8 L1:f8 L2:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/TRIA3_COMP_CPLX",
     "EID:i8 PLY:i8 X1R:f8 Y1R:f8 T1R:f8 L1R:f8 L2R:f8 X1I:f8 Y1I:f8 T1I:f8 L1I:f8 L2I:f8 "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/TRIA3_CPLX",
     "EID:i8 FD1:f8 X1R:f8 X1I:f8 Y1R:f8 Y1I:f8 TXY1R:f8 TXY1I:f8 FD2:f8 X2R:f8 X2I:f8 Y2R:f8 "
     "Y2I:f8 TXY2R:f8 TXY2I:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/TRIA6",
     "EID:i8 TERM:S4 GRID:i8[4] FD1:f8[4] X1:f8[4] Y1:f8[4] TXY1:f8[4] FD2:f8[4] X2:f8[4] Y2:f8[4] "
     "TXY2:f8[4] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/TRIA6_CPLX",
     "EID:i8 TERM:S4 GRID:i8[4] FD1:f8[4] X1R:f8[4] X1I:f8[4] Y1R:f8[4] Y1I:f8[4] TXY1R:f8[4] "
     "TXY1I:f8[4] FD2:f8[4] X2R:f8[4] X2I:f8[4] Y2R:f8[4] Y2I:f8[4] TXY2R:f8[4] TXY2I:f8[4] "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/TRIAR_COMP",
     "EID:i8 PLY:i8 X1:f8 Y1:f8 T1:f8 L1:f8 L2:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/TRIAR_COMP_CPLX",
     "EID:i8 PLY:i8 X1R:f8 Y1R:f8 T1R:f8 L1R:f8 L2R:f8 X1I:f8 Y1I:f8 T1I:f8 L1I:f8 L2I:f8 "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/TRIAR_CPLX",
     "EID:i8 TERM:S4 GRID:i8[4] FD1:f8[4] X1R:f8[4] X1I:f8[4] Y1R:f8[4] Y1I:f8[4] TXY1R:f8[4] "
     "TXY1I:f8[4] FD2:f8[4] X2R:f8[4] X2I:f8[4] Y2R:f8[4] Y2I:f8[4] TXY2R:f8[4] TXY2I:f8[4] "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/TUBE", "EID:i8 AS:f8 MSA:f8 TS:f8 MST:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRAIN/TUBE_CPLX", "EID:i8 ASR:f8 ASI:f8 TSR:f8 TSI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/BAR",
     "EID:i8 X1A:f8 X2A:f8 X3A:f8 X4A:f8 AX:f8 MAXA:f8 MINA:f8 MST:f8 X1B:f8 X2B:f8 X3B:f8 X4B:f8 "
     "MAXB:f8 MINB:f8 MSC:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/BARS",
     "EID:i8 SD:f8 XC:f8 XD:f8 XE:f8 XF:f8 AX:f8 MAX:f8 MIN:f8 MS:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/BAR_CPLX",
     "EID:i8 X1AR:f8 X2AR:f8 X3AR:f8 X4AR:f8 AXR:f8 X1AI:f8 X2AI:f8 X3AI:f8 X4AI:f8 AXI:f8 X1BR:f8 "
     "X2BR:f8 X3BR:f8 X4BR:f8 X1BI:f8 X2BI:f8 X3BI:f8 X4BI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/BEAM",
     "EID:i8 GRID:i8[11] SD:f8[11] XC:f8[11] XD:f8[11] XE:f8[11] XF:f8[11] MAX:f8[11] MIN:f8[11] "
     "MST:f8[11] MSC:f8[11] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/BEAM_CPLX",
     "EID:i8 GRID:i8[11] SD:f8[11] XCR:f8[11] XDR:f8[11] XER:f8[11] XFR:f8[11] XCI:f8[11] "
     "XDI:f8[11] XEI:f8[11] XFI:f8[11] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/CONROD", "EID:i8 A:f8 MSA:f8 T:f8 MST:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/CONROD_CPLX", "EID:i8 AR:f8 AI:f8 TR:f8 TI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/ELAS1", "EID:i8 S:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/ELAS1_CPLX", "EID:i8 SR:f8 SI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/ELAS2", "EID:i8 S:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/ELAS2_CPLX", "EID:i8 SR:f8 SI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/ELAS3", "EID:i8 S:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/ELAS3_CPLX", "EID:i8 SR:f8 SI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/HEXA",
     "EID:i8 CID:i8 CTYPE:S4 NODEF:i8 GRID:i8[9] X:f8[9] Y:f8[9] Z:f8[9] TXY:f8[9] TYZ:f8[9] "
     "TZX:f8[9] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/HEXA_CPLX",
     "EID:i8 CID:i8 CTYPE:S4 NODEF:i8 GRID:i8[9] XR:f8[9] YR:f8[9] ZR:f8[9] TXYR:f8[9] TYZR:f8[9] "
     "TZXR:f8[9] XI:f8[9] YI:f8[9] ZI:f8[9] TXYI:f8[9] TYZI:f8[9] TZXI:f8[9] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/PENTA",
     "EID:i8 CID:i8 CTYPE:S4 NODEF:i8 GRID:i8[7] X:f8[7] Y:f8[7] Z:f8[7] TXY:f8[7] TYZ:f8[7] "
     "TZX:f8[7] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/PENTA_CPLX",
     "EID:i8 CID:i8 CTYPE:S4 NODEF:i8 GRID:i8[7] XR:f8[7] YR:f8[7] ZR:f8[7] TXYR:f8[7] TYZR:f8[7] "
     "TZXR:f8[7] XI:f8[7] YI:f8[7] ZI:f8[7] TXYI:f8[7] TYZI:f8[7] TZXI:f8[7] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/QUAD4_COMP",
     "EID:i8 PLY:i8 X1:f8 Y1:f8 T1:f8 L1:f8 L2:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/QUAD4_COMP_CPLX",
     "EID:i8 PLY:i8 X1R:f8 Y1R:f8 T1R:f8 L1R:f8 L2R:f8 X1I:f8 Y1I:f8 T1I:f8 L1I:f8 L2I:f8 "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/QUAD8",
     "EID:i8 TERM:S4 GRID:i8[5] FD1:f8[5] X1:f8[5] Y1:f8[5] TXY1:f8[5] FD2:f8[5] X2:f8[5] Y2:f8[5] "
     "TXY2:f8[5] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/QUAD8_CPLX",
     "EID:i8 TERM:S4 GRID:i8[5] FD1:f8[5] X1R:f8[5] X1I:f8[5] Y1R:f8[5] Y1I:f8[5] TXY1R:f8[5] "
     "TXY1I:f8[5] FD2:f8[5] X2R:f8[5] X2I:f8[5] Y2R:f8[5] Y2I:f8[5] TXY2R:f8[5] TXY2I:f8[5] "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/QUADR_COMP",
     "EID:i8 PLY:i8 X1:f8 Y1:f8 T1:f8 L1:f8 L2:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/QUADR_COMP_CPLX",
     "EID:i8 PLY:i8 X1R:f8 Y1R:f8 T1R:f8 L1R:f8 L2R:f8 X1I:f8 Y1I:f8 T1I:f8 L1I:f8 L2I:f8 "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/QUADR_CPLX",
     "EID:i8 TERM:S4 GRID:i8[5] FD1:f8[5] X1R:f8[5] X1I:f8[5] Y1R:f8[5] Y1I:f8[5] TXY1R:f8[5] "
     "TXY1I:f8[5] FD2:f8[5] X2R:f8[5] X2I:f8[5] Y2R:f8[5] Y2I:f8[5] TXY2R:f8[5] TXY2I:f8[5] "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/QUAD_CN",
     "EID:i8 TERM:S4 GRID:i8[5] FD1:f8[5] X1:f8[5] Y1:f8[5] TXY1:f8[5] FD2:f8[5] X2:f8[5] Y2:f8[5] "
     "TXY2:f8[5] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/QUAD_CN_CPLX",
     "EID:i8 TERM:S4 GRID:i8[5] FD1:f8[5] X1R:f8[5] X1I:f8[5] Y1R:f8[5] Y1I:f8[5] TXY1R:f8[5] "
     "TXY1I:f8[5] FD2:f8[5] X2R:f8[5] X2I:f8[5] Y2R:f8[5] Y2I:f8[5] TXY2R:f8[5] TXY2I:f8[5] "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/ROD", "EID:i8 A:f8 MSA:f8 T:f8 MST:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/ROD_CPLX", "EID:i8 AR:f8 AI:f8 TR:f8 TI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/SHEAR", "EID:i8 TMAX:f8 TAVG:f8 MS:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/SHEAR_CPLX",
     "EID:i8 TMAXR:f8 TMAXI:f8 TAVGR:f8 TAVGI:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/TETRA",
     "EID:i8 CID:i8 CTYPE:S4 NODEF:i8 GRID:i8[5] X:f8[5] Y:f8[5] Z:f8[5] TXY:f8[5] TYZ:f8[5] "
     "TZX:f8[5] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/TETRA_CPLX",
     "EID:i8 CID:i8 CTYPE:S4 NODEF:i8 GRID:i8[5] XR:f8[5] YR:f8[5] ZR:f8[5] TXYR:f8[5] TYZR:f8[5] "
     "TZXR:f8[5] XI:f8[5] YI:f8[5] ZI:f8[5] TXYI:f8[5] TYZI:f8[5] TZXI:f8[5] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/TRIA3",
     "EID:i8 FD1:f8 X1:f8 Y1:f8 TXY1:f8 FD2:f8 X2:f8 Y2:f8 TXY2:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/TRIA3_COMP",
     "EID:i8 PLY:i8 X1:f8 Y1:f8 T1:f8 L1:f8 L2:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/TRIA3_COMP_CPLX",
     "EID:i8 PLY:i8 X1R:f8 Y1R:f8 T1R:f8 L1R:f8 L2R:f8 X1I:f8 Y1I:f8 T1I:f8 L1I:f8 L2I:f8 "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/TRIA3_CPLX",
     "EID:i8 FD1:f8 X1R:f8 X1I:f8 Y1R:f8 Y1I:f8 TXY1R:f8 TXY1I:f8 FD2:f8 X2R:f8 X2I:f8 Y2R:f8 "
     "Y2I:f8 TXY2R:f8 TXY2I:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/TRIA6",
     "EID:i8 TERM:S4 GRID:i8[4] FD1:f8[4] X1:f8[4] Y1:f8[4] TXY1:f8[4] FD2:f8[4] X2:f8[4] Y2:f8[4] "
     "TXY2:f8[4] DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/TRIA6_CPLX",
     "EID:i8 TERM:S4 GRID:i8[4] FD1:f8[4] X1R:f8[4] X1I:f8[4] Y1R:f8[4] Y1I:f8[4] TXY1R:f8[4] "
     "TXY1I:f8[4] FD2:f8[4] X2R:f8[4] X2I:f8[4] Y2R:f8[4] Y2I:f8[4] TXY2R:f8[4] TXY2I:f8[4] "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/TRIAR_COMP",
     "EID:i8 PLY:i8 X1:f8 Y1:f8 T1:f8 L1:f8 L2:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/TRIAR_COMP_CPLX",
     "EID:i8 PLY:i8 X1R:f8 Y1R:f8 T1R:f8 L1R:f8 L2R:f8 X1I:f8 Y1I:f8 T1I:f8 L1I:f8 L2I:f8 "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/TRIAR_CPLX",
     "EID:i8 TERM:S4 GRID:i8[4] FD1:f8[4] X1R:f8[4] X1I:f8[4] Y1R:f8[4] Y1I:f8[4] TXY1R:f8[4] "
     "TXY1I:f8[4] FD2:f8[4] X2R:f8[4] X2I:f8[4] Y2R:f8[4] Y2I:f8[4] TXY2R:f8[4] TXY2I:f8[4] "
     "DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/TUBE", "EID:i8 AS:f8 MSA:f8 TS:f8 MST:f8 DOMAIN_ID:i8"},
    {"RESULT/ELEMENTAL/STRESS/TUBE_CPLX", "EID:i8 ASR:f8 ASI:f8 TSR:f8 TSI:f8 DOMAIN_ID:i8"},
    {"RESULT/NODAL/APPLIED_LOAD", "ID:i8 X:f8 Y:f8 Z:f8 RX:f8 RY:f8 RZ:f8 DOMAIN_ID:i8"},
    {"RESULT/NODAL/APPLIED_LOAD_CPLX",
     "ID:i8 XR:f8 YR:f8 ZR:f8 RXR:f8 RYR:f8 RZR:f8 XI:f8 YI:f8 ZI:f8 RXI:f8 RYI:f8 RZI:f8 "
     "DOMAIN_ID:i8"},
    {"RESULT/NODAL/DISPLACEMENT", "ID:i8 X:f8 Y:f8 Z:f8 RX:f8 RY:f8 RZ:f8 DOMAIN_ID:i8"},
    {"RESULT/NODAL/DISPLACEMENT_CPLX",
     "ID:i8 XR:f8 YR:f8 ZR:f8 RXR:f8 RYR:f8 RZR:f8 XI:f8 YI:f8 ZI:f8 RXI:f8 RYI:f8 RZI:f8 "
     "DOMAIN_ID:i8"},
    {"RESULT/NODAL/EIGENVECTOR", "ID:i8 X:f8 Y:f8 Z:f8 RX:f8 RY:f8 RZ:f8 DOMAIN_ID:i8"},
    {"RESULT/NODAL/EIGENVECTOR_CPLX",
     "ID:i8 XR:f8 YR:f8 ZR:f8 RXR:f8 RYR:f8 RZR:f8 XI:f8 YI:f8 ZI:f8 RXI:f8 RYI:f8 RZI:f8 "
     "DOMAIN_ID:i8"},
    {"RESULT/NODAL/GRID_FORCE",
     "ID:i8 EID:i8 ELNAME:S8 F1:f8 F2:f8 F3:f8 M1:f8 M2:f8 M3:f8 DOMAIN_ID:i8"},
    {"RESULT/NODAL/KINETIC_ENERGY",
     "ID:i8 TYPE:i8 KET1:f8 KET2:f8 KET3:f8 KER1:f8 KER2:f8 KER3:f8 DOMAIN_ID:i8"},
    {"RESULT/NODAL/MPC_FORCE", "ID:i8 X:f8 Y:f8 Z:f8 RX:f8 RY:f8 RZ:f8 DOMAIN_ID:i8"},
    {"RESULT/NODAL/SPC_FORCE", "ID:i8 X:f8 Y:f8 Z:f8 RX:f8 RY:f8 RZ:f8 DOMAIN_ID:i8"},
    {"RESULT/NODAL/SPC_FORCE_CPLX",
     "ID:i8 XR:f8 YR:f8 ZR:f8 RXR:f8 RYR:f8 RZR:f8 XI:f8 YI:f8 ZI:f8 RXI:f8 RYI:f8 RZI:f8 "
     "DOMAIN_ID:i8"},
    {"RESULT/NODAL/TEMPERATURE", "ID:i8 VALUE:f8 DOMAIN_ID:i8"},
    {"RESULT/NODAL/VELOCITY", "ID:i8 X:f8 Y:f8 Z:f8 RX:f8 RY:f8 RZ:f8 DOMAIN_ID:i8"},
};
// END GENERATED SCHEMA

// The order a clash between two families' property ids is reported in.
constexpr int kNh5wUsedOrder[] = {kNh5wPshell, kNh5wPsolid, kNh5wProd,  kNh5wPtube,
                                  kNh5wPbar,   kNh5wPbeam,  kNh5wPelas, kNh5wPdamp,
                                  kNh5wPvisc,  kNh5wPshear, kNh5wPcomp};

Nh5wValues nh5w_property_values(const Mesh& rMesh) {
    return detail::nastran_property_values(rMesh, nh5_value_cards(), "Nastran HDF5");
}

/// The PCOMP scalars the field data gives (`Z0`, `NSM`, `SB`, `FT`, `TREF`, `GE`), by id.
Nh5wValues nh5w_pcomp_values(const Mesh& rMesh) {
    Nh5wValues out;
    for (const std::string& name : rMesh.FieldDataNames()) {
        static const std::string prefix = "nastran:PCOMP_";
        if (!name.starts_with(prefix))
            continue;
        const std::size_t colon = name.find(':', prefix.size());
        if (colon == std::string::npos)
            continue;
        const std::string digits = name.substr(prefix.size(), colon - prefix.size());
        const std::string member = name.substr(colon + 1);
        if (digits.empty() || digits.size() > 15 ||
            digits.find_first_not_of("0123456789") != std::string::npos)
            continue;
        if (member != "Z0" && member != "NSM" && member != "SB" && member != "FT" &&
            member != "TREF" && member != "GE")
            continue;
        const NDArray& a = rMesh.FieldData(name);
        if (a.Size() != 1)
            nh5w_fail("'" + name + "' must hold one value");
        out[{"PCOMP", std::stoll(digits)}][member] =
            member == "FT" ? static_cast<double>(detail::Int64View(a).Data()[0])
                           : detail::DoubleView(a).Data()[0];
    }
    return out;
}

}  // namespace

Nh5wModel::Nh5wModel(const Mesh& rMesh) {
    mSignature = detail::nastran_signature(rMesh);
    mValues = nh5w_property_values(rMesh);
    for (auto& [key, members] : nh5w_pcomp_values(rMesh))
        mValues[key].insert(members.begin(), members.end());
    mPlies = detail::nastran_plies(rMesh, "Nastran HDF5");
    mBeams = detail::nastran_named_arrays(rMesh, "PBEAM");
    // MAT5, MAT8 and MAT9 values have no table here: their ids are MAT1s.
    for (const std::string& name : rMesh.FieldDataNames())
        for (const char* card : {"MAT5", "MAT8", "MAT9"}) {
            const std::string prefix = std::string("nastran:") + card + "_";
            if (!name.starts_with(prefix))
                continue;
            const std::size_t colon = name.find(':', prefix.size());
            if (colon == std::string::npos)
                continue;
            const std::string digits = name.substr(prefix.size(), colon - prefix.size());
            if (!digits.empty() && digits.size() <= 15 &&
                digits.find_first_not_of("0123456789") == std::string::npos)
                mOtherMaterials.emplace(card, std::stoll(digits));
        }
    mNpoints = rMesh.NumPoints();
    mNodeIds = detail::nastran_node_ids(rMesh, mNpoints, "Nastran HDF5");
    {
        const NDArray& pts = rMesh.Points();
        const std::size_t dim = rMesh.PointDim();
        const detail::DoubleView view(pts);
        mPoints.assign(mNpoints * 3, 0.0);
        for (std::size_t i = 0; i < mNpoints; ++i)
            for (std::size_t k = 0; k < 3 && k < dim; ++k)
                mPoints[3 * i + k] = view.Data()[i * dim + k];
    }
    const std::set<std::int64_t> ptube = detail::nastran_region_pids(rMesh, "PTUBE");
    const bool have_card = rMesh.HasCellData("nastran:card");
    std::int64_t sequential = 1;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cb = rMesh.Cells(b);
        const detail::NastranTypeSpec* spec = detail::nastran_type_spec(cb.Type());
        if (spec == nullptr) {
            if (cb.NumCells() > 0)
                mSkipped.insert(cb.Type());
            continue;
        }
        Nh5wBlock blk;
        detail::nastran_fill_block(rMesh, b, *spec, mNpoints, sequential, "Nastran HDF5", blk);
        std::vector<std::int64_t> codes;
        if (have_card) {
            const NDArray& a = rMesh.CellData("nastran:card", b);
            if (a.Size() != blk.mCount)
                nh5w_fail("'nastran:card' must have one value per cell");
            const detail::Int64View view(a);
            codes.assign(view.Data(), view.Data() + blk.mCount);
        }
        const bool line_or_vertex = cb.Type() == "line" || cb.Type() == "vertex";
        std::vector<bool> keep(blk.mCount, true);
        blk.mCards.assign(blk.mCount, kNh5wNumCards);
        for (std::size_t i = 0; i < blk.mCount; ++i) {
            if (have_card && line_or_vertex) {
                // Cards with no table here come back too (CBUSH, CGAP, CMASS1, CMASS2,
                // CONM1); `nh5w_card_index` tells them apart.
                const char* name = detail::nastran_line_card(codes[i]);
                if (name == nullptr) {
                    keep[i] = false;
                    mUnwritten.insert(detail::nastran_card_name(codes[i]));
                } else if (!detail::nastran_block_holds(cb.Type(), name)) {
                    nh5w_fail("a '" + cb.Type() + "' block cannot hold " + name + " cards");
                } else if (detail::nastran_card_index(kNh5wCards, name) == kNh5wNumCards) {
                    keep[i] = false;  // a card with no table here
                    mUnwritten.insert(name);
                } else {
                    blk.mCards[i] = detail::nastran_card_index(kNh5wCards, name);
                }
            } else if (have_card && codes[i] == 31) {
                // A quad is a CSHEAR; no other cell type holds one.
                if (cb.Type() == "quad") {
                    blk.mCards[i] = detail::nastran_card_index(kNh5wCards, "CSHEAR");
                } else {
                    keep[i] = false;
                    mUnwritten.insert("CSHEAR");
                }
            } else if (spec->mCard != nullptr) {
                blk.mCards[i] = detail::nastran_card_index(kNh5wCards, spec->mCard);
            } else {
                const std::int64_t pid = blk.mPids[i];
                blk.mCards[i] =
                    detail::nastran_card_index(kNh5wCards, pid <= 0                ? "CONROD"
                                                           : ptube.count(pid) != 0 ? "CTUBE"
                                                                                   : "CROD");
            }
        }
        const std::size_t cbar = detail::nastran_card_index(kNh5wCards, "CBAR");
        const std::size_t cbeam = detail::nastran_card_index(kNh5wCards, "CBEAM");
        const std::size_t celas2 = detail::nastran_card_index(kNh5wCards, "CELAS2");
        const std::size_t cdamp2 = detail::nastran_card_index(kNh5wCards, "CDAMP2");
        for (std::size_t i = 0; i < blk.mCount; ++i)
            if (keep[i] && blk.mCards[i] == cbar && !rMesh.HasCellData("nastran:x") &&
                !rMesh.HasCellData("nastran:g0"))
                nh5w_fail("a CBAR needs its orientation: nastran:x, or nastran:g0 for a G0");
        for (std::size_t i = 0; i < blk.mCount; ++i) {
            if (keep[i] && blk.mCards[i] == celas2 && !rMesh.HasCellData("nastran:k"))
                nh5w_fail("a CELAS2 needs its value: nastran:k");
            if (keep[i] && blk.mCards[i] == cdamp2 && !rMesh.HasCellData("nastran:b"))
                nh5w_fail("a CDAMP2 needs its value: nastran:b");
        }
        for (std::size_t i = 0; i < blk.mCount; ++i)
            if (keep[i] && blk.mCards[i] == cbeam && !rMesh.HasCellData("nastran:x") &&
                !rMesh.HasCellData("nastran:g0"))
                nh5w_fail("a CBEAM needs its orientation: nastran:x, or nastran:g0 for a G0");
        std::size_t kept = 0;
        for (const bool k : keep)
            kept += k ? 1 : 0;
        if (kept == 0)
            continue;
        // A spring's or damper's components (mComps).
        detail::nastran_read_components(rMesh, b, "Nastran HDF5", blk);
        // The card fields of each row, from the cell data of its own card only.
        blk.mBar.assign(blk.mCount * kNh5wBarWidth, 0.0);
        const auto read_field = [&](const char* pName, std::initializer_list<std::size_t> Cards,
                                    std::size_t Lo, std::size_t Width) {
            detail::nastran_read_field(rMesh, b, pName, Cards, Lo, Width, kNh5wBarWidth,
                                       "Nastran HDF5", blk);
        };
        read_field("nastran:x", {cbar, cbeam}, 0, 3);
        read_field("nastran:g0", {cbar, cbeam}, 3, 1);
        read_field("nastran:pin", {cbar, cbeam}, 4, 2);
        read_field("nastran:w", {cbar, cbeam}, 6, 6);
        read_field("nastran:k", {celas2}, 0, 1);
        read_field("nastran:ge", {celas2}, 1, 1);
        read_field("nastran:s", {celas2}, 2, 1);
        read_field("nastran:b", {cdamp2}, 0, 1);
        if (kept < blk.mCount)
            detail::nastran_compact_block(keep, kept, kNh5wBarWidth, blk);
        mBlocks.push_back(std::move(blk));
    }
    for (const Nh5wBlock& blk : mBlocks)
        for (const std::int64_t e : blk.mEids)
            if (e <= 0)
                nh5w_fail("element ids must be positive");
    {
        // A card's table is keyed by element id; two cards may share one.
        std::vector<std::pair<std::size_t, std::int64_t>> keyed;
        for (const Nh5wBlock& blk : mBlocks)
            for (std::size_t r = 0; r < blk.mCount; ++r)
                keyed.emplace_back(blk.mCards[r], blk.mEids[r]);
        std::sort(keyed.begin(), keyed.end());
        if (std::adjacent_find(keyed.begin(), keyed.end()) != keyed.end())
            nh5w_fail("element ids are not unique");
    }
    mRows = detail::nastran_rows_by_card(mBlocks, kNh5wNumCards);
    for (const Nh5wBlock& blk : mBlocks)
        for (std::size_t r = 0; r < blk.mCount; ++r) {
            const Nh5wProp prop = kNh5wCards[blk.mCards[r]].mProp;
            if (prop != kNh5wNoProp)
                mProps[prop].insert(blk.mPids[r]);
        }
    // A shell whose property has plies is a PCOMP, not a PSHELL.
    for (auto it = mProps[kNh5wPshell].begin(); it != mProps[kNh5wPshell].end();) {
        if (mPlies.count(*it) != 0) {
            mProps[kNh5wPcomp].insert(*it);
            it = mProps[kNh5wPshell].erase(it);
        } else {
            ++it;
        }
    }
    std::map<std::int64_t, int> used;
    for (const int prop : kNh5wUsedOrder)
        for (const std::int64_t p : mProps[prop]) {
            const auto it = used.find(p);
            if (it != used.end())
                nh5w_fail("property id " + std::to_string(p) + " is used by " +
                          kNh5wPropNames[it->second] + " and " + kNh5wPropNames[prop] +
                          " elements: shells, solids and rods need ids of their own");
            used[p] = prop;
        }
    for (const auto& [pid, prop] : used)
        if (pid <= 0)
            nh5w_fail("property ids must be positive");
    MaterialCards();  // refuses a material id given as two cards
}

std::map<std::int64_t, std::string> Nh5wModel::MaterialCards() const {
    std::set<std::pair<std::string, std::int64_t>> given = mOtherMaterials;
    for (const auto& [key, members] : mValues)
        if (key.first == "MAT1" || key.first == "MAT2" || key.first == "MAT4")
            given.insert(key);
    std::map<std::int64_t, std::string> cards;
    for (const auto& [card, ident] : given) {
        const auto [it, added] = cards.emplace(ident, card);
        if (!added)
            nh5w_fail("material id " + std::to_string(ident) + " is given as both " + it->second +
                      " and " + card + " field data");
    }
    return cards;
}

Nh5wColumn nh5w_ints(std::string Name, std::vector<std::int64_t> Values, std::size_t Arity) {
    Nh5wColumn c;
    c.mName = std::move(Name);
    c.mArity = Arity;
    c.mI = std::move(Values);
    return c;
}

Nh5wColumn nh5w_string4(std::string Name, const std::string& rValue, std::size_t Rows) {
    Nh5wColumn c;
    c.mName = std::move(Name);
    c.mString = true;
    std::string cell = rValue.substr(0, 4);
    cell.resize(4, '\0');
    for (std::size_t r = 0; r < Rows; ++r)
        c.mS += cell;
    return c;
}

Nh5wColumn nh5w_floats(std::string Name, std::vector<double> Values, std::size_t Arity) {
    Nh5wColumn c;
    c.mName = std::move(Name);
    c.mFloat = true;
    c.mArity = Arity;
    c.mF = std::move(Values);
    return c;
}

Nh5wColumn* nh5w_find(std::vector<Nh5wColumn>& rColumns, const std::string& rName) {
    for (Nh5wColumn& c : rColumns)
        if (c.mName == rName)
            return &c;
    return nullptr;
}

/// Create the group at an absolute path, with the groups above it, unless it exists.
void nh5w_require_group(hid_t File, const std::string& rPath) {
    if (nh5_is_group(File, rPath))
        return;
    h5::Hid lcpl(H5Pcreate(H5P_LINK_CREATE), H5Pclose);
    H5Pset_create_intermediate_group(lcpl, 1);
    h5::Hid g(H5Gcreate2(File, rPath.c_str(), lcpl, H5P_DEFAULT, H5P_DEFAULT), H5Gclose);
    if (!g.Valid())
        nh5w_fail("could not create the group " + rPath);
}

/// A compound dataset at an absolute path, from its columns (equal row counts).
void nh5w_write_table(hid_t File, const std::string& rPath,
                      const std::vector<Nh5wColumn>& rColumns) {
    const std::size_t rows = rColumns.empty() ? 0 : rColumns.front().Rows();
    std::size_t record = 0;
    std::vector<std::size_t> offsets;
    for (const Nh5wColumn& c : rColumns) {
        if (c.Rows() != rows)
            nh5w_fail("internal error: column " + c.mName + " of " + rPath + " has " +
                      std::to_string(c.Rows()) + " rows, not " + std::to_string(rows));
        offsets.push_back(record);
        record += c.Bytes();
    }
    h5::Hid file_type(H5Tcreate(H5T_COMPOUND, record), H5Tclose);
    h5::Hid mem_type(H5Tcreate(H5T_COMPOUND, record), H5Tclose);
    std::vector<h5::Hid> keep;
    for (std::size_t k = 0; k < rColumns.size(); ++k) {
        const Nh5wColumn& c = rColumns[k];
        hid_t file_member = c.mFloat ? H5T_IEEE_F64LE : H5T_STD_I64LE;
        hid_t mem_member = c.mFloat ? H5T_NATIVE_DOUBLE : H5T_NATIVE_INT64;
        if (c.mString) {
            keep.emplace_back(H5Tcopy(H5T_C_S1), H5Tclose);
            H5Tset_size(keep.back(), 4);
            H5Tset_strpad(keep.back(), H5T_STR_NULLPAD);
            file_member = mem_member = keep.back();
        }
        if (c.mArity > 1) {
            const hsize_t dims[1] = {static_cast<hsize_t>(c.mArity)};
            keep.emplace_back(H5Tarray_create2(file_member, 1, dims), H5Tclose);
            file_member = keep.back();
            keep.emplace_back(H5Tarray_create2(mem_member, 1, dims), H5Tclose);
            mem_member = keep.back();
        }
        H5Tinsert(file_type, c.mName.c_str(), offsets[k], file_member);
        H5Tinsert(mem_type, c.mName.c_str(), offsets[k], mem_member);
    }
    std::vector<char> buffer(record * rows);
    for (std::size_t k = 0; k < rColumns.size(); ++k) {
        const Nh5wColumn& c = rColumns[k];
        for (std::size_t r = 0; r < rows; ++r)
            std::memcpy(buffer.data() + r * record + offsets[k],
                        c.mString  ? static_cast<const void*>(c.mS.data() + r * 4 * c.mArity)
                        : c.mFloat ? static_cast<const void*>(c.mF.data() + r * c.mArity)
                                   : static_cast<const void*>(c.mI.data() + r * c.mArity),
                        c.Bytes());
    }
    const hsize_t dim = static_cast<hsize_t>(rows);
    h5::Hid space(H5Screate_simple(1, &dim, nullptr), H5Sclose);
    h5::Hid dset(
        H5Dcreate2(File, rPath.c_str(), file_type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT),
        H5Dclose);
    if (!dset.Valid())
        nh5w_fail("could not create the table " + rPath);
    if (rows > 0 && H5Dwrite(dset, mem_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, buffer.data()) < 0)
        nh5w_fail("could not write the table " + rPath);
}

namespace {

// MSC's columns of a table: the schema the fixtures froze.
struct Nh5wSchemaColumn {
    std::string mName;
    char mKind;  // 'i' int64, 'f' float64, 's' 4-byte string
    std::size_t mArity;
};

/// The columns of the table at @p rPath (below `/NASTRAN`), or null for a table the fixtures
/// do not hold.
const std::vector<Nh5wSchemaColumn>* nh5w_schema(const std::string& rPath) {
    static std::map<std::string, std::vector<Nh5wSchemaColumn>> cache = [] {
        std::map<std::string, std::vector<Nh5wSchemaColumn>> out;
        for (const Nh5wSchemaEntry& entry : kNh5wSchema) {
            std::vector<Nh5wSchemaColumn> columns;
            const std::string text = entry.mColumns;
            std::size_t at = 0;
            while (at < text.size()) {
                std::size_t end = text.find(' ', at);
                if (end == std::string::npos)
                    end = text.size();
                const std::string item = text.substr(at, end - at);
                at = end + 1;
                const std::size_t colon = item.find(':');
                const std::string name = item.substr(0, colon);
                std::string kind = item.substr(colon + 1);
                std::size_t arity = 1;
                const std::size_t bracket = kind.find('[');
                if (bracket != std::string::npos) {
                    arity = static_cast<std::size_t>(std::stoul(kind.substr(bracket + 1)));
                    kind = kind.substr(0, bracket);
                }
                columns.push_back({name, kind[0] == 'S' ? 's' : kind == "f8" ? 'f' : 'i', arity});
            }
            out[entry.mPath] = std::move(columns);
        }
        return out;
    }();
    const auto it = cache.find(rPath);
    return it == cache.end() ? nullptr : &it->second;
}

/// Column @p rSrc as MSC's column of kind @p Kind and @p Arity for @p Rows rows: the first
/// entries of a wider column, zeros after a narrower one.
Nh5wColumn nh5w_fit(const Nh5wColumn& rSrc, const std::string& rName, char Kind, std::size_t Arity,
                    std::size_t Rows) {
    if (Kind == 's') {
        Nh5wColumn c = rSrc;
        c.mName = rName;
        return c;
    }
    Nh5wColumn out;
    out.mName = rName;
    out.mFloat = Kind == 'f';
    out.mArity = Arity;
    const std::size_t wide = Rows == 0 ? 1 : std::max<std::size_t>(rSrc.mArity, 1);
    const auto value = [&](std::size_t R, std::size_t K) -> double {
        const std::size_t at = R * wide + K;
        return rSrc.mFloat ? rSrc.mF[at] : static_cast<double>(rSrc.mI[at]);
    };
    const auto ivalue = [&](std::size_t R, std::size_t K) -> std::int64_t {
        const std::size_t at = R * wide + K;
        return rSrc.mFloat ? static_cast<std::int64_t>(rSrc.mF[at]) : rSrc.mI[at];
    };
    for (std::size_t r = 0; r < Rows; ++r)
        for (std::size_t k = 0; k < Arity; ++k) {
            const bool have = k < wide;
            if (out.mFloat)
                out.mF.push_back(have ? value(r, k) : 0.0);
            else
                out.mI.push_back(have ? ivalue(r, k) : 0);
        }
    return out;
}

}  // namespace

/// The columns of the table at @p rPath: MSC's columns in MSC's order, each from @p Provided
/// or its default (zeros, 'CEN/' for a shell's TERM, 'GRID' for a solid's CTYPE, its corner
/// count for NODEF), then any provided column MSC's table lacks, before `DOMAIN_ID`. A table the
/// fixtures do not hold is its provided columns.
std::vector<Nh5wColumn> nh5w_fill(const std::string& rPath, std::vector<Nh5wColumn> Provided,
                                  std::size_t Rows) {
    const std::vector<Nh5wSchemaColumn>* spec = nh5w_schema(rPath);
    if (spec == nullptr)
        return Provided;
    std::size_t grid_arity = 0;
    for (const Nh5wSchemaColumn& c : *spec)
        if (c.mName == "GRID")
            grid_arity = c.mArity;
    std::vector<Nh5wColumn> out;
    std::set<std::string> names;
    for (const Nh5wSchemaColumn& c : *spec) {
        names.insert(c.mName);
        Nh5wColumn* given = nh5w_find(Provided, c.mName);
        if (given != nullptr) {
            out.push_back(nh5w_fit(*given, c.mName, c.mKind, c.mArity, Rows));
            continue;
        }
        if (c.mName == "TERM") {
            out.push_back(nh5w_string4("TERM", "CEN/", Rows));
        } else if (c.mName == "CTYPE") {
            out.push_back(nh5w_string4("CTYPE", "GRID", Rows));
        } else if (c.mKind == 's') {
            out.push_back(nh5w_string4(c.mName, "", Rows));
        } else if (c.mName == "NODEF") {
            out.push_back(nh5w_ints("NODEF", std::vector<std::int64_t>(
                                                 Rows, static_cast<std::int64_t>(
                                                           grid_arity > 0 ? grid_arity - 1 : 0))));
        } else if (c.mName == "DOMAIN_ID") {
            out.push_back(nh5w_ints("DOMAIN_ID", std::vector<std::int64_t>(Rows, 1)));
        } else if (c.mKind == 'f') {
            out.push_back(
                nh5w_floats(c.mName, std::vector<double>(Rows * c.mArity, 0.0), c.mArity));
        } else {
            out.push_back(
                nh5w_ints(c.mName, std::vector<std::int64_t>(Rows * c.mArity, 0), c.mArity));
        }
    }
    std::vector<Nh5wColumn> extras;
    for (Nh5wColumn& c : Provided)
        if (names.count(c.mName) == 0)
            extras.push_back(std::move(c));
    if (!extras.empty()) {
        Nh5wColumn last;
        const bool has_last = !out.empty() && out.back().mName == "DOMAIN_ID";
        if (has_last) {
            last = std::move(out.back());
            out.pop_back();
        }
        for (Nh5wColumn& c : extras)
            out.push_back(std::move(c));
        if (has_last)
            out.push_back(std::move(last));
    }
    return out;
}

namespace {

// Columns the MSC tables carry beyond the ones the reader uses, and the value this writer
// gives them: kind 'i' (int64), 'f' (float64) or 's' (a 4-byte string, `mText`), `mArity`
// values per row.
struct Nh5wSpecCol {
    const char* mName;
    char mKind;
    std::size_t mArity;
    double mValue;
    const char* mText;
};

/// Set row `Row` of the columns named in `rValues` (a float or an integer column).
void nh5w_set_values(std::vector<Nh5wColumn>& rColumns, std::size_t Row,
                     const std::map<std::string, double>& rValues) {
    for (Nh5wColumn& c : rColumns) {
        const auto it = rValues.find(c.mName);
        if (it == rValues.end() || c.mString || c.mArity != 1)
            continue;
        if (c.mFloat)
            c.mF[Row] = it->second;
        else
            c.mI[Row] = static_cast<std::int64_t>(it->second);
    }
}

std::vector<Nh5wColumn> nh5w_filled(std::size_t Rows, const std::vector<Nh5wSpecCol>& rSpec) {
    std::vector<Nh5wColumn> out;
    for (const Nh5wSpecCol& c : rSpec) {
        if (c.mKind == 's')
            out.push_back(nh5w_string4(c.mName, c.mText, Rows));
        else if (c.mKind == 'f')
            out.push_back(
                nh5w_floats(c.mName, std::vector<double>(Rows * c.mArity, c.mValue), c.mArity));
        else
            out.push_back(nh5w_ints(
                c.mName,
                std::vector<std::int64_t>(Rows * c.mArity, static_cast<std::int64_t>(c.mValue)),
                c.mArity));
    }
    return out;
}

const std::vector<Nh5wSpecCol>& nh5w_element_extra(std::string_view Card) {
    static const std::vector<Nh5wSpecCol> none;
    static const std::vector<Nh5wSpecCol> quad4 = {{"THETA", 'f', 1, 0.0, ""},
                                                   {"ZOFFS", 'f', 1, 0.0, ""},
                                                   {"TFLAG", 'i', 1, 0, ""},
                                                   {"T", 'f', 4, 0.0, ""},
                                                   {"MCID", 'i', 1, -1, ""}};
    static const std::vector<Nh5wSpecCol> quad8 = {{"T", 'f', 4, 0.0, ""},
                                                   {"THETA", 'f', 1, 0.0, ""},
                                                   {"ZOFFS", 'f', 1, 0.0, ""},
                                                   {"TFLAG", 'i', 1, 0, ""},
                                                   {"MCID", 'i', 1, -1, ""}};
    static const std::vector<Nh5wSpecCol> tria3 = {{"THETA", 'f', 1, 0.0, ""},
                                                   {"ZOFFS", 'f', 1, 0.0, ""},
                                                   {"TFLAG", 'i', 1, 0, ""},
                                                   {"T", 'f', 3, 0.0, ""},
                                                   {"MCID", 'i', 1, -1, ""}};
    static const std::vector<Nh5wSpecCol> tria6 = {{"THETA", 'f', 1, 0.0, ""},
                                                   {"ZOFFS", 'f', 1, 0.0, ""},
                                                   {"T", 'f', 3, 0.0, ""},
                                                   {"TFLAG", 'i', 1, 0, ""},
                                                   {"MCID", 'i', 1, -1, ""}};
    if (Card == "CQUAD" || Card == "CQUAD4")
        return quad4;
    if (Card == "CQUAD8")
        return quad8;
    if (Card == "CTRIA3")
        return tria3;
    if (Card == "CTRIA6")
        return tria6;
    return none;
}

const std::vector<Nh5wSpecCol>& nh5w_property_columns(int Prop) {
    static const std::vector<Nh5wSpecCol> prod = {{"MID", 'i', 1, 1, ""},
                                                  {"A", 'f', 1, 1.0, ""},
                                                  {"J", 'f', 1, 0.0, ""},
                                                  {"C", 'f', 1, 0.0, ""},
                                                  {"NSM", 'f', 1, 0.0, ""}};
    static const std::vector<Nh5wSpecCol> pshell = {
        {"MID1", 'i', 1, 1, ""},  {"T", 'f', 1, 1.0, ""},   {"MID2", 'i', 1, -1, ""},
        {"BK", 'f', 1, 1.0, ""},  {"MID3", 'i', 1, -1, ""}, {"TS", 'f', 1, 5.0 / 6.0, ""},
        {"NSM", 'f', 1, 0.0, ""}, {"Z1", 'f', 1, -0.5, ""}, {"Z2", 'f', 1, 0.5, ""},
        {"MID4", 'i', 1, -1, ""}};
    static const std::vector<Nh5wSpecCol> psolid = {
        {"MID", 'i', 1, 1, ""},    {"CORDM", 'i', 1, 0, ""}, {"IN", 'i', 1, 0, ""},
        {"STRESS", 'i', 1, 0, ""}, {"ISOP", 'i', 1, 0, ""},  {"FCTN", 's', 1, 0, "SMEC"}};
    static const std::vector<Nh5wSpecCol> ptube = {{"MID", 'i', 1, 1, ""},
                                                   {"OD", 'f', 1, 1.0, ""},
                                                   {"T", 'f', 1, 0.0, ""},
                                                   {"NSM", 'f', 1, 0.0, ""}};
    switch (Prop) {
        case kNh5wProd:
            return prod;
        case kNh5wPshell:
            return pshell;
        case kNh5wPsolid:
            return psolid;
        default:
            return ptube;
    }
}

/// The 11 slots of a PBEAM station.
std::size_t nh5w_pbeam_slot(std::size_t I, std::size_t N) {
    return I == 0 ? std::size_t{0} : I == N - 1 ? std::size_t{10} : I;
}

/// A PBEAM's station arrays as `(11, 16)` rows of SO, XXB, A, I1, I2, I12, J, NSM and the outline
/// points C, D, E, F (the columns C1...F2), from the id's field data; an id with none gets one
/// segment of constant section, with A, I1, I2 and J of 1.
struct Nh5wPbeam {
    std::int64_t mMid = 1, mNseg = 1, mCcf = 1;
    std::vector<double> mSlots;  // 11 x 16
};

Nh5wPbeam nh5w_pbeam(std::int64_t Pid, const Nh5wArrays& rArrays) {
    static const std::map<std::string, std::vector<double>> none;
    const auto beam = rArrays.find(Pid);
    const auto& given = beam == rArrays.end() ? none : beam->second;
    const auto scalar = [&](const char* pName, double Default) {
        const auto it = given.find(pName);
        return it == given.end() || it->second.empty() ? Default : it->second[0];
    };
    Nh5wPbeam out;
    out.mMid = static_cast<std::int64_t>(scalar("MID", 1));
    out.mNseg = static_cast<std::int64_t>(scalar("NSEG", 1));
    out.mCcf = static_cast<std::int64_t>(scalar("CCF", 1));
    if (out.mNseg < 1 || out.mNseg > 10)
        nh5w_fail("PBEAM " + std::to_string(Pid) + " has " + std::to_string(out.mNseg) +
                  " segments; a PBEAM holds 1 to 10");
    const auto n = static_cast<std::size_t>(out.mNseg) + 1;
    static const char* const station_names[] = {"SO", "XXB", "A", "I1", "I2", "I12", "J", "NSM"};
    static const char* const point_names[] = {"C1", "C2", "D1", "D2"};
    const auto values = [&](const char* pName, std::size_t Count, std::vector<double> Default) {
        const auto it = given.find(pName);
        if (it == given.end())
            return Default;
        if (it->second.size() != Count)
            nh5w_fail("'nastran:PBEAM_" + std::to_string(Pid) + ":" + pName + "' must have " +
                      std::to_string(Count) + " value(s)");
        return it->second;
    };
    out.mSlots.assign(std::size_t{11} * 16, 0.0);
    for (std::size_t m = 0; m < 8; ++m) {
        std::vector<double> def(n, std::string_view(station_names[m]) == "NSM" ||
                                           std::string_view(station_names[m]) == "I12"
                                       ? 0.0
                                       : 1.0);
        if (std::string_view(station_names[m]) == "XXB") {
            const double step = n > 1 ? 1.0 / static_cast<double>(n - 1) : 0.0;
            for (std::size_t i = 0; i < n; ++i)
                def[i] = static_cast<double>(i) * step;
            def.back() = n > 1 ? 1.0 : 0.0;
        }
        const std::vector<double> v = values(station_names[m], n, def);
        for (std::size_t i = 0; i < n; ++i)
            out.mSlots[nh5w_pbeam_slot(i, n) * 16 + m] = v[i];
    }
    for (std::size_t p = 0; p < 4; ++p) {
        const std::vector<double> v =
            values(point_names[p], 2 * n, std::vector<double>(2 * n, 0.0));
        for (std::size_t i = 0; i < n; ++i) {
            out.mSlots[nh5w_pbeam_slot(i, n) * 16 + 8 + 2 * p] = v[2 * i];
            out.mSlots[nh5w_pbeam_slot(i, n) * 16 + 9 + 2 * p] = v[2 * i + 1];
        }
    }
    return out;
}

/// The columns of a card the writer fills from the schema (see `nh5w_fill`).
std::vector<Nh5wColumn> nh5w_bar_card(const Nh5wCard& rCard, const std::vector<std::int64_t>& rEid,
                                      const std::vector<std::int64_t>& rPid,
                                      const std::vector<std::int64_t>& rNodes,
                                      const std::vector<std::int64_t>& rComps,
                                      const std::vector<double>& rBar) {
    const std::size_t n = rEid.size();
    const std::size_t w = rCard.mWidth;
    const auto node = [&](std::size_t K) {
        std::vector<std::int64_t> out(n);
        for (std::size_t i = 0; i < n; ++i)
            out[i] = rNodes[i * w + K];
        return out;
    };
    const auto comp = [&](std::size_t K) {
        std::vector<std::int64_t> out(n);
        for (std::size_t i = 0; i < n; ++i)
            out[i] = rComps[2 * i + K];
        return out;
    };
    const auto bar = [&](std::size_t Lo, std::size_t Width) {
        std::vector<double> out(n * Width);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t k = 0; k < Width; ++k)
                out[i * Width + k] = rBar[i * kNh5wBarWidth + Lo + k];
        return out;
    };
    const auto bar_int = [&](std::size_t Lo) {
        std::vector<std::int64_t> out(n);
        for (std::size_t i = 0; i < n; ++i)
            out[i] = static_cast<std::int64_t>(rBar[i * kNh5wBarWidth + Lo]);
        return out;
    };
    const std::string_view name = rCard.mName;
    std::vector<Nh5wColumn> out;
    out.push_back(nh5w_ints("EID", rEid));
    if (name == "CBAR" || name == "CBEAM") {
        std::vector<std::int64_t> flag(n);
        const std::vector<std::int64_t> g0 = bar_int(3);
        for (std::size_t i = 0; i < n; ++i)
            flag[i] = g0[i] != 0 ? 2 : 1;
        out.push_back(nh5w_ints("PID", rPid));
        out.push_back(nh5w_ints("GA", node(0)));
        out.push_back(nh5w_ints("GB", node(1)));
        if (name == "CBAR") {
            out.push_back(nh5w_ints("FLAG", flag));
            for (std::size_t k = 0; k < 3; ++k)
                out.push_back(nh5w_floats("X" + std::to_string(k + 1), bar(k, 1)));
            out.push_back(nh5w_ints("GO", g0));
            out.push_back(nh5w_ints("PA", bar_int(4)));
            out.push_back(nh5w_ints("PB", bar_int(5)));
            const char* const w_names[6] = {"W1A", "W2A", "W3A", "W1B", "W2B", "W3B"};
            for (std::size_t k = 0; k < 6; ++k)
                out.push_back(nh5w_floats(w_names[k], bar(6 + k, 1)));
        } else {
            out.push_back(nh5w_floats("X", bar(0, 3), 3));
            out.push_back(nh5w_ints("G0", g0));
            out.push_back(nh5w_ints("F", flag));
            out.push_back(nh5w_ints("PA", bar_int(4)));
            out.push_back(nh5w_ints("PB", bar_int(5)));
            out.push_back(nh5w_floats("WA", bar(6, 3), 3));
            out.push_back(nh5w_floats("WB", bar(9, 3), 3));
        }
        return out;
    }
    if (name == "CELAS2" || name == "CDAMP2") {
        out.push_back(nh5w_floats(name == "CELAS2" ? "K" : "B", bar(0, 1)));
    } else if (name == "CELAS1" || name == "CDAMP1") {
        out.push_back(nh5w_ints("PID", rPid));
    } else if (name == "CSHEAR" || name == "CVISC") {
        out.push_back(nh5w_ints("PID", rPid));
        out.push_back(nh5w_ints("G", rNodes, w));
        return out;
    } else {  // PLOTEL
        out.push_back(nh5w_ints("G", rNodes, w));
        return out;
    }
    out.push_back(nh5w_ints("G1", node(0)));
    out.push_back(nh5w_ints("G2", node(1)));
    out.push_back(nh5w_ints("C1", comp(0)));
    out.push_back(nh5w_ints("C2", comp(1)));
    if (name == "CELAS2") {
        out.push_back(nh5w_floats("GE", bar(1, 1)));
        out.push_back(nh5w_floats("S", bar(2, 1)));
    }
    return out;
}

void nh5w_write_materials(hid_t File, const Nh5wModel& rModel) {
    // The materials the properties name (MID, default 1) and those given.
    std::set<std::int64_t> mids;
    const auto mid_of = [&](const char* pCard, std::int64_t Pid, const char* pMember) {
        const auto given = rModel.Values().find({pCard, Pid});
        if (given != rModel.Values().end()) {
            const auto it = given->second.find(pMember);
            if (it != given->second.end())
                return static_cast<std::int64_t>(it->second);
        }
        return std::int64_t{1};
    };
    for (const std::int64_t pid : rModel.Props(kNh5wPshell))
        mids.insert(mid_of("PSHELL", pid, "MID1"));
    for (const int prop : {kNh5wProd, kNh5wPsolid, kNh5wPtube, kNh5wPbar, kNh5wPshear})
        for (const std::int64_t pid : rModel.Props(prop))
            mids.insert(mid_of(kNh5wPropNames[prop], pid, "MID"));
    for (const std::int64_t pid : rModel.Props(kNh5wPbeam))
        mids.insert(nh5w_pbeam(pid, rModel.Beams()).mMid);
    for (const std::int64_t pid : rModel.Props(kNh5wPcomp))
        for (const auto& ply : rModel.Plies().at(pid))
            mids.insert(static_cast<std::int64_t>(ply[0]));
    const std::map<std::int64_t, std::string> cards = rModel.MaterialCards();
    // any card given an id (the other cards' values are not written: those ids are MAT1s)
    for (const auto& [mid, card] : cards)
        mids.insert(mid);
    {
        std::set<std::int64_t> other;
        for (const auto& [key, members] : rModel.Values())
            if (key.first == "MAT1")
                other.insert(key.second);
    }
    // MAT5, MAT8 and MAT9 ids were folded into `cards` by the model; list them with the rest.
    if (mids.empty())
        return;
    nh5w_require_group(File, "/NASTRAN/INPUT/MATERIAL");
    std::map<std::string, std::vector<std::int64_t>> by_card = {
        {"MAT1", {}}, {"MAT2", {}}, {"MAT4", {}}};
    for (const std::int64_t mid : mids) {
        const auto at = cards.find(mid);
        const std::string card = at == cards.end() ? "MAT1" : at->second;
        by_card[by_card.count(card) ? card : "MAT1"].push_back(mid);
    }
    for (const auto& [card, ids] : by_card) {
        if (ids.empty())
            continue;
        std::vector<Nh5wColumn> columns;
        if (card == "MAT1") {
            columns = nh5w_filled(ids.size(), {{"MID", 'i', 1, 1, ""},
                                               {"E", 'f', 1, 1.0, ""},
                                               {"G", 'f', 1, 0.0, ""},
                                               {"NU", 'f', 1, 0.3, ""},
                                               {"RHO", 'f', 1, 0.0, ""},
                                               {"A", 'f', 1, 0.0, ""},
                                               {"TREF", 'f', 1, 0.0, ""},
                                               {"GE", 'f', 1, 0.0, ""},
                                               {"ST", 'f', 1, 0.0, ""},
                                               {"SC", 'f', 1, 0.0, ""},
                                               {"SS", 'f', 1, 0.0, ""},
                                               {"MCSID", 'i', 1, 0, ""}});
            std::size_t k = 0;
            for (const std::int64_t mid : ids) {
                std::map<std::string, double> values;
                const auto given = rModel.Values().find({"MAT1", mid});
                if (given != rModel.Values().end())
                    values = given->second;
                values["MID"] = static_cast<double>(mid);
                nh5w_set_values(columns, k, values);
                ++k;
            }
            columns.push_back(nh5w_ints("DOMAIN_ID", std::vector<std::int64_t>(ids.size(), 1)));
        } else {
            std::vector<Nh5wColumn> provided = {nh5w_ints("MID", ids)};
            for (const Nh5ValueCard& c : nh5_value_cards()) {
                if (card != c.mCard)
                    continue;
                for (const Nh5Member& m : c.mMembers) {
                    std::vector<double> floats;
                    std::vector<std::int64_t> ints;
                    for (const std::int64_t mid : ids) {
                        double v = m.mDefault;
                        const auto given = rModel.Values().find({card, mid});
                        if (given != rModel.Values().end()) {
                            const auto it = given->second.find(m.mName);
                            if (it != given->second.end())
                                v = it->second;
                        }
                        floats.push_back(v);
                        ints.push_back(static_cast<std::int64_t>(v));
                    }
                    const std::string column = m.mColumn != nullptr ? m.mColumn : m.mName;
                    provided.push_back(m.mInt ? nh5w_ints(column, std::move(ints))
                                              : nh5w_floats(column, std::move(floats)));
                }
            }
            columns = nh5w_fill("INPUT/MATERIAL/" + card, std::move(provided), ids.size());
        }
        nh5w_write_table(File, "/NASTRAN/INPUT/MATERIAL/" + card, columns);
    }
}

}  // namespace

void nh5w_write_model(hid_t File, const Nh5wModel& rModel) {
    const std::size_t n = rModel.NumPoints();
    auto domain = [](std::size_t Rows) {
        return nh5w_ints("DOMAIN_ID", std::vector<std::int64_t>(Rows, 1));
    };
    nh5w_require_group(File, "/NASTRAN/INPUT");
    nh5w_write_table(File, "/NASTRAN/INPUT/DOMAINS",
                     {nh5w_ints("ID", {1}), nh5w_ints("SE", {0}), nh5w_ints("AFPM", {0}),
                      nh5w_ints("TRMC", {0}), nh5w_ints("MODULE", {1})});
    nh5w_require_group(File, "/NASTRAN/INPUT/NODE");
    nh5w_write_table(
        File, "/NASTRAN/INPUT/NODE/GRID",
        {nh5w_ints("ID", rModel.NodeIds()), nh5w_ints("CP", std::vector<std::int64_t>(n, 0)),
         nh5w_floats("X", rModel.Points(), 3), nh5w_ints("CD", std::vector<std::int64_t>(n, 0)),
         nh5w_ints("PS", std::vector<std::int64_t>(n, 0)),
         nh5w_ints("SEID", std::vector<std::int64_t>(n, 0)), domain(n)});
    nh5w_require_group(File, "/NASTRAN/INPUT/ELEMENT");
    for (std::size_t c = 0; c < kNh5wNumCards; ++c) {
        const auto& rows = rModel.Rows(c);
        if (rows.empty())
            continue;
        const Nh5wCard& card = kNh5wCards[c];
        std::vector<std::int64_t> eid, pid, nodes(rows.size() * card.mWidth, 0);
        std::vector<std::int64_t> comps;
        std::vector<double> bar;
        for (std::size_t r = 0; r < rows.size(); ++r) {
            const Nh5wBlock& blk = rModel.Blocks()[rows[r].mBlock];
            eid.push_back(rows[r].mEid);
            pid.push_back(blk.mPids[rows[r].mRow]);
            comps.push_back(blk.mComps[2 * rows[r].mRow]);
            comps.push_back(blk.mComps[2 * rows[r].mRow + 1]);
            bar.insert(bar.end(),
                       blk.mBar.begin() + static_cast<long>(rows[r].mRow * kNh5wBarWidth),
                       blk.mBar.begin() + static_cast<long>((rows[r].mRow + 1) * kNh5wBarWidth));
            const std::int64_t* conn = blk.mConn.data() + rows[r].mRow * blk.mNodes;
            for (std::size_t k = 0; k < blk.mNodes; ++k) {
                const std::size_t at = (blk.mNodes > card.mLinear && card.mPerm != nullptr)
                                           ? static_cast<std::size_t>(card.mPerm[k])
                                           : k;
                if (at < card.mWidth)
                    nodes[r * card.mWidth + at] =
                        rModel.NodeIds()[static_cast<std::size_t>(conn[k])];
            }
        }
        const std::string_view name = card.mName;
        if (name == "CBAR" || name == "CBEAM" || name == "CDAMP1" || name == "CDAMP2" ||
            name == "CELAS1" || name == "CELAS2" || name == "CSHEAR" || name == "CVISC" ||
            name == "PLOTEL") {
            nh5w_write_table(
                File, std::string("/NASTRAN/INPUT/ELEMENT/") + card.mName,
                nh5w_fill(std::string("INPUT/ELEMENT/") + card.mName,
                          nh5w_bar_card(card, eid, pid, nodes, comps, bar), rows.size()));
            continue;
        }
        std::vector<Nh5wColumn> columns;
        if (name == "CONROD") {
            std::vector<std::int64_t> g1, g2;
            for (std::size_t r = 0; r < rows.size(); ++r) {
                g1.push_back(nodes[r * 2]);
                g2.push_back(nodes[r * 2 + 1]);
            }
            columns.push_back(nh5w_ints("EID", eid));
            columns.push_back(nh5w_ints("G1", g1));
            columns.push_back(nh5w_ints("G2", g2));
            for (auto& col : nh5w_filled(rows.size(), {{"MID", 'i', 1, 1, ""},
                                                       {"A", 'f', 1, 1.0, ""},
                                                       {"J", 'f', 1, 0.0, ""},
                                                       {"C", 'f', 1, 0.0, ""},
                                                       {"NSM", 'f', 1, 0.0, ""}}))
                columns.push_back(std::move(col));
        } else if (name == "CONM2") {
            columns.push_back(nh5w_ints("EID", eid));
            columns.push_back(nh5w_ints("G", nodes));
            for (auto& col : nh5w_filled(rows.size(), {{"CID", 'i', 1, 0, ""},
                                                       {"M", 'f', 1, 1.0, ""},
                                                       {"X1", 'f', 1, 0.0, ""},
                                                       {"X2", 'f', 1, 0.0, ""},
                                                       {"X3", 'f', 1, 0.0, ""},
                                                       {"I1", 'f', 1, 0.0, ""},
                                                       {"I2", 'f', 2, 0.0, ""},
                                                       {"I3", 'f', 3, 0.0, ""}}))
                columns.push_back(std::move(col));
        } else {
            columns.push_back(nh5w_ints("EID", eid));
            columns.push_back(nh5w_ints("PID", pid));
            columns.push_back(nh5w_ints("G", nodes, card.mWidth));
            for (auto& col : nh5w_filled(rows.size(), nh5w_element_extra(name)))
                columns.push_back(std::move(col));
        }
        columns.push_back(domain(rows.size()));
        nh5w_write_table(File, std::string("/NASTRAN/INPUT/ELEMENT/") + card.mName, columns);
    }
    nh5w_require_group(File, "/NASTRAN/INPUT/PROPERTY");
    for (const int prop : {kNh5wProd, kNh5wPshell, kNh5wPsolid, kNh5wPtube}) {
        const auto& pids = rModel.Props(prop);
        if (pids.empty())
            continue;
        std::vector<Nh5wColumn> columns;
        columns.push_back(nh5w_ints("PID", std::vector<std::int64_t>(pids.begin(), pids.end())));
        for (auto& col : nh5w_filled(pids.size(), nh5w_property_columns(prop)))
            columns.push_back(std::move(col));
        std::size_t k = 0;
        for (const std::int64_t pid : pids) {
            const auto given = rModel.Values().find({kNh5wPropNames[prop], pid});
            if (given != rModel.Values().end())
                nh5w_set_values(columns, k, given->second);
            ++k;
        }
        columns.push_back(domain(pids.size()));
        nh5w_write_table(File, std::string("/NASTRAN/INPUT/PROPERTY/") + kNh5wPropNames[prop],
                         columns);
    }
    for (const int prop : {kNh5wPbar, kNh5wPelas, kNh5wPdamp, kNh5wPvisc, kNh5wPshear}) {
        const auto& pids = rModel.Props(prop);
        if (pids.empty())
            continue;
        std::vector<Nh5wColumn> provided = {
            nh5w_ints("PID", std::vector<std::int64_t>(pids.begin(), pids.end()))};
        for (const Nh5ValueCard& c : nh5_value_cards()) {
            if (std::string_view(c.mCard) != kNh5wPropNames[prop])
                continue;
            for (const Nh5Member& m : c.mMembers) {
                std::vector<double> floats;
                std::vector<std::int64_t> ints;
                for (const std::int64_t pid : pids) {
                    double v = m.mDefault;
                    const auto given = rModel.Values().find({kNh5wPropNames[prop], pid});
                    if (given != rModel.Values().end()) {
                        const auto it = given->second.find(m.mName);
                        if (it != given->second.end())
                            v = it->second;
                    }
                    floats.push_back(v);
                    ints.push_back(static_cast<std::int64_t>(v));
                }
                provided.push_back(m.mInt ? nh5w_ints(m.mName, std::move(ints))
                                          : nh5w_floats(m.mName, std::move(floats)));
            }
        }
        nh5w_write_table(File, std::string("/NASTRAN/INPUT/PROPERTY/") + kNh5wPropNames[prop],
                         nh5w_fill(std::string("INPUT/PROPERTY/") + kNh5wPropNames[prop],
                                   std::move(provided), pids.size()));
    }
    if (const auto& pids = rModel.Props(kNh5wPbeam); !pids.empty()) {
        std::vector<std::int64_t> pid_list(pids.begin(), pids.end()), mid, nsegs, ccf;
        static const char* const member_names[] = {"SO", "XXB", "A",  "I1", "I2", "I12",
                                                   "J",  "NSM", "C1", "C2", "D1", "D2",
                                                   "E1", "E2",  "F1", "F2"};
        std::vector<std::vector<double>> slots(16);
        for (const std::int64_t pid : pids) {
            const Nh5wPbeam beam = nh5w_pbeam(pid, rModel.Beams());
            mid.push_back(beam.mMid);
            nsegs.push_back(beam.mNseg);
            ccf.push_back(beam.mCcf);
            for (std::size_t m = 0; m < 16; ++m)
                for (std::size_t s = 0; s < 11; ++s)
                    slots[m].push_back(beam.mSlots[s * 16 + m]);
        }
        std::vector<Nh5wColumn> provided = {nh5w_ints("PID", pid_list), nh5w_ints("MID", mid),
                                            nh5w_ints("NSEGS", nsegs), nh5w_ints("CCF", ccf)};
        for (std::size_t m = 0; m < 16; ++m)
            provided.push_back(nh5w_floats(member_names[m], std::move(slots[m]), 11));
        nh5w_write_table(File, "/NASTRAN/INPUT/PROPERTY/PBEAM",
                         nh5w_fill("INPUT/PROPERTY/PBEAM", std::move(provided), pids.size()));
    }
    if (const auto& pids = rModel.Props(kNh5wPcomp); !pids.empty()) {
        nh5w_require_group(File, "/NASTRAN/INPUT/PROPERTY/PCOMP");
        std::vector<std::int64_t> pid_list(pids.begin(), pids.end()), nplies, pos, len, ft;
        std::map<std::string, std::vector<double>> scalars;
        std::vector<double> mid, t, theta, sout;
        std::int64_t position = 0;
        for (const std::int64_t pid : pids) {
            const auto& plies = rModel.Plies().at(pid);
            nplies.push_back(static_cast<std::int64_t>(plies.size()));
            pos.push_back(position);
            len.push_back(static_cast<std::int64_t>(plies.size()));
            position += static_cast<std::int64_t>(plies.size());
            const auto given = rModel.Values().find({"PCOMP", pid});
            for (const char* member : {"Z0", "NSM", "SB", "TREF", "GE"}) {
                double v = 0.0;
                if (given != rModel.Values().end()) {
                    const auto it = given->second.find(member);
                    if (it != given->second.end())
                        v = it->second;
                }
                scalars[member].push_back(v);
            }
            std::int64_t f = 0;
            if (given != rModel.Values().end()) {
                const auto it = given->second.find("FT");
                if (it != given->second.end())
                    f = static_cast<std::int64_t>(it->second);
            }
            ft.push_back(f);
            for (const auto& ply : plies) {
                mid.push_back(ply[0]);
                t.push_back(ply[1]);
                theta.push_back(ply[2]);
                sout.push_back(ply[3]);
            }
        }
        std::vector<Nh5wColumn> head = {nh5w_ints("PID", pid_list),
                                        nh5w_ints("NPLIES", nplies),
                                        nh5w_floats("Z0", scalars["Z0"]),
                                        nh5w_floats("NSM", scalars["NSM"]),
                                        nh5w_floats("SB", scalars["SB"]),
                                        nh5w_ints("FT", ft),
                                        nh5w_floats("TREF", scalars["TREF"]),
                                        nh5w_floats("GE", scalars["GE"]),
                                        nh5w_ints("PLY_POS", pos),
                                        nh5w_ints("PLY_LEN", len)};
        nh5w_write_table(File, "/NASTRAN/INPUT/PROPERTY/PCOMP/IDENTITY",
                         nh5w_fill("INPUT/PROPERTY/PCOMP/IDENTITY", std::move(head), pids.size()));
        std::vector<std::int64_t> mid_i(mid.begin(), mid.end()), sout_i(sout.begin(), sout.end());
        std::vector<Nh5wColumn> ply = {
            nh5w_ints("MID", std::move(mid_i)), nh5w_floats("T", std::move(t)),
            nh5w_floats("THETA", std::move(theta)), nh5w_ints("SOUT", std::move(sout_i))};
        nh5w_write_table(File, "/NASTRAN/INPUT/PROPERTY/PCOMP/PLY",
                         nh5w_fill("INPUT/PROPERTY/PCOMP/PLY", std::move(ply), mid.size()));
    }
    nh5w_write_materials(File, rModel);
}

}  // namespace meshioplusplus::detail::nh5_detail

#endif  // MESHIOPLUSPLUS_HAS_HDF5
