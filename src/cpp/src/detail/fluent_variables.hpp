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

#pragma once

/**
 * @file fluent_variables.hpp
 * @brief Names for the variables of Ansys Fluent's data files, by the id a legacy
 *        `.dat` section carries. The ids and names are Fluent's own (`xfile.h`), as
 *        VTK's `vtkFLUENTReader` (BSD-3-Clause) lists them, in lower case.
 */

// System includes
#include <algorithm>
#include <array>
#include <cstdint>
#include <string>
#include <string_view>
#include <utility>

namespace meshioplusplus::detail {

/// `(id, name)`, by id.
inline constexpr std::array<std::pair<std::int64_t, std::string_view>, 311> kFluentVariables = {{
    {1, "pressure"},
    {2, "momentum"},
    {3, "temperature"},
    {4, "enthalpy"},
    {5, "tke"},
    {6, "ted"},
    {7, "species"},
    {8, "g"},
    {9, "wswirl"},
    {10, "dpms_mass"},
    {11, "dpms_mom"},
    {12, "dpms_energy"},
    {13, "dpms_species"},
    {14, "dvolume_dt"},
    {15, "body_forces"},
    {16, "fmean"},
    {17, "fvar"},
    {18, "mass_flux"},
    {19, "wall_shear"},
    {20, "boundary_heat_flux"},
    {21, "boundary_rad_heat_flux"},
    {22, "old_pressure"},
    {23, "pollut"},
    {24, "dpms_p1_s"},
    {25, "dpms_p1_ap"},
    {26, "wall_gas_temperature"},
    {27, "dpms_p1_diff"},
    {28, "dr_surf"},
    {29, "w_m1"},
    {30, "w_m2"},
    {31, "dpms_burnout"},
    {32, "dpms_concentration"},
    {33, "pdf_mw"},
    {34, "dpms_wswirl"},
    {35, "yplus"},
    {36, "yplus_utau"},
    {37, "wall_shear_swirl"},
    {38, "wall_t_inner"},
    {39, "pollut0"},
    {40, "pollut1"},
    {41, "wall_g_inner"},
    {42, "premixc"},
    {43, "premixc_t"},
    {44, "premixc_rate"},
    {45, "pollut2"},
    {46, "pollut3"},
    {47, "mass_flux_m1"},
    {48, "mass_flux_m2"},
    {49, "grid_flux"},
    {50, "do_i"},
    {51, "do_recon_i"},
    {52, "do_energy_source"},
    {53, "do_irrad"},
    {54, "do_qminus"},
    {55, "do_irrad_old"},
    {56, "do_iwx"},
    {57, "do_iwy"},
    {58, "do_iwz"},
    {59, "mach"},
    {60, "slip_u"},
    {61, "slip_v"},
    {62, "slip_w"},
    {63, "sdr"},
    {64, "sdr_m1"},
    {65, "sdr_m2"},
    {66, "pollut4"},
    {67, "granular_temperature"},
    {68, "granular_temperature_m1"},
    {69, "granular_temperature_m2"},
    {70, "vflux"},
    {80, "vflux_m1"},
    {90, "vflux_m2"},
    {91, "do_qnet"},
    {92, "do_qtrans"},
    {93, "do_qrefl"},
    {94, "do_qabs"},
    {95, "pollut5"},
    {96, "wall_dist"},
    {97, "solar_source"},
    {98, "solar_qrefl"},
    {99, "solar_qabs"},
    {100, "solar_qtrans"},
    {101, "density"},
    {102, "mu_lam"},
    {103, "mu_turb"},
    {104, "cp"},
    {105, "ktc"},
    {106, "vgs_dtrm"},
    {107, "vgf_dtrm"},
    {108, "rstress"},
    {109, "thread_rad_flux"},
    {110, "spe_q"},
    {111, "x_velocity"},
    {112, "y_velocity"},
    {113, "z_velocity"},
    {114, "wall_velocity"},
    {115, "x_velocity_m1"},
    {116, "y_velocity_m1"},
    {117, "z_velocity_m1"},
    {118, "phase_mass"},
    {119, "tke_m1"},
    {120, "ted_m1"},
    {121, "pollut6"},
    {122, "x_velocity_m2"},
    {123, "y_velocity_m2"},
    {124, "z_velocity_m2"},
    {126, "tke_m2"},
    {127, "ted_m2"},
    {128, "ruu"},
    {129, "rvv"},
    {130, "rww"},
    {131, "ruv"},
    {132, "rvw"},
    {133, "ruw"},
    {134, "dpms_erosion"},
    {135, "dpms_accretion"},
    {136, "fmean2"},
    {137, "fvar2"},
    {138, "enthalpy_m1"},
    {139, "enthalpy_m2"},
    {140, "fmean_m1"},
    {141, "fmean_m2"},
    {142, "fvar_m1"},
    {143, "fvar_m2"},
    {144, "fmean2_m1"},
    {145, "fmean2_m2"},
    {146, "fvar2_m1"},
    {147, "fvar2_m2"},
    {148, "premixc_m1"},
    {149, "premixc_m2"},
    {150, "vof"},
    {151, "vof_1"},
    {152, "vof_2"},
    {153, "vof_3"},
    {154, "vof_4"},
    {160, "vof_m1"},
    {161, "vof_1_m1"},
    {162, "vof_2_m1"},
    {163, "vof_3_m1"},
    {164, "vof_4_m1"},
    {170, "vof_m2"},
    {171, "vof_1_m2"},
    {172, "vof_2_m2"},
    {173, "vof_3_m2"},
    {174, "vof_4_m2"},
    {180, "volume_m2"},
    {181, "wall_grid_velocity"},
    {182, "pollut7"},
    {183, "pollut8"},
    {184, "pollut9"},
    {185, "pollut10"},
    {186, "pollut11"},
    {187, "pollut12"},
    {188, "pollut13"},
    {190, "t_aux"},
    {191, "t_ap_aux"},
    {192, "total_pressure"},
    {193, "total_temperature"},
    {194, "nrbc_dc"},
    {195, "dp_tmfr"},
    {400, "pressure_mean"},
    {401, "pressure_rms"},
    {402, "x_velocity_mean"},
    {403, "x_velocity_rms"},
    {404, "y_velocity_mean"},
    {405, "y_velocity_rms"},
    {406, "z_velocity_mean"},
    {407, "z_velocity_rms"},
    {408, "temperature_mean"},
    {409, "temperature_rms"},
    {410, "vof_mean"},
    {411, "vof_rms"},
    {412, "pressure_m1"},
    {413, "pressure_m2"},
    {414, "granular_temperature_mean"},
    {415, "granular_temperature_rms"},
    {500, "nut"},
    {501, "nut_m1"},
    {502, "nut_m2"},
    {503, "ruu_m1"},
    {504, "rvv_m1"},
    {505, "rww_m1"},
    {506, "ruv_m1"},
    {507, "rvw_m1"},
    {508, "ruw_m1"},
    {509, "ruu_m2"},
    {510, "rvv_m2"},
    {511, "rww_m2"},
    {512, "ruv_m2"},
    {513, "rvw_m2"},
    {514, "ruw_m2"},
    {515, "energy_m1"},
    {516, "energy_m2"},
    {517, "density_m1"},
    {518, "density_m2"},
    {519, "dpms_pdf_1"},
    {520, "dpms_pdf_2"},
    {521, "v2"},
    {522, "v2_m1"},
    {523, "v2_m2"},
    {524, "fel"},
    {525, "fel_m1"},
    {526, "fel_m2"},
    {527, "lke"},
    {528, "lke_m1"},
    {529, "lke_m2"},
    {530, "shell_cell_t"},
    {531, "shell_face_t"},
    {532, "shell_cell_energy_m1"},
    {533, "shell_cell_energy_m2"},
    {540, "dpms_tke"},
    {541, "dpms_d"},
    {542, "dpms_o"},
    {543, "dpms_tke_ruu"},
    {544, "dpms_tke_rvv"},
    {545, "dpms_tke_rww"},
    {546, "dpms_tke_ruv"},
    {547, "dpms_tke_rvw"},
    {548, "dpms_tke_ruw"},
    {549, "dpms_ds_mass"},
    {550, "dpms_ds_energy"},
    {551, "dpms_ds_tke"},
    {552, "dpms_ds_d"},
    {553, "dpms_ds_o"},
    {554, "dpms_ds_tke_ruu"},
    {555, "dpms_ds_tke_rvv"},
    {556, "dpms_ds_tke_rww"},
    {557, "dpms_ds_tke_ruv"},
    {558, "dpms_ds_tke_rvw"},
    {559, "dpms_ds_tke_ruw"},
    {560, "dpms_ds_pdf_1"},
    {561, "dpms_ds_pdf_2"},
    {562, "dpms_ds_emiss"},
    {563, "dpms_ds_abs"},
    {564, "dpms_ds_scat"},
    {565, "dpms_ds_burnout"},
    {566, "dpms_ds_mom"},
    {567, "dpms_ds_wswirl"},
    {580, "mu_turb_l"},
    {581, "mu_turb_s"},
    {582, "tke_trans"},
    {583, "tke_trans_m1"},
    {584, "tke_trans_m2"},
    {585, "mu_turb_w"},
    {600, "delh"},
    {601, "dpms_mom_ap"},
    {602, "dpms_wswirl_ap"},
    {603, "x_pull"},
    {604, "y_pull"},
    {605, "z_pull"},
    {606, "liqf"},
    {610, "pdft_qbar"},
    {611, "pdft_phi"},
    {612, "pdft_q_ta"},
    {613, "pdft_svol_ta"},
    {614, "pdft_mass_ta"},
    {615, "pdft_t4_ta"},
    {620, "micro_mix_fvar1"},
    {621, "micro_mix_fvar2"},
    {622, "micro_mix_fvar3"},
    {623, "micro_mix_fvar1_m1"},
    {624, "micro_mix_fvar2_m1"},
    {625, "micro_mix_fvar3_m1"},
    {626, "micro_mix_fvar1_m2"},
    {627, "micro_mix_fvar2_m2"},
    {628, "micro_mix_fvar3_m2"},
    {630, "scad_les"},
    {635, "ufla_y"},
    {636, "ufla_y_m1"},
    {637, "ufla_y_m2"},
    {645, "crev_mass"},
    {646, "crev_enrg"},
    {647, "crev_mom"},
    {650, "acoustics_model"},
    {651, "ac_receivers_data"},
    {652, "dpdt_rms"},
    {653, "ac_pressure_m1"},
    {654, "ac_periodic_index"},
    {655, "ac_periodic_ps"},
    {656, "ac_f_normal"},
    {657, "ac_f_centroid"},
    {660, "ignite"},
    {661, "ignite_m1"},
    {662, "ignite_m2"},
    {663, "ignite_rate"},
    {680, "wall_shear_mean"},
    {681, "uv_mean"},
    {682, "uw_mean"},
    {683, "vw_mean"},
    {684, "ut_mean"},
    {685, "vt_mean"},
    {686, "wt_mean"},
    {687, "boundary_heat_flux_mean"},
    {910, "granular_pressure"},
    {911, "dpms_ds_p1_s"},
    {912, "dpms_ds_p1_ap"},
    {913, "dpms_ds_p1_diff"},
    {970, "udm_i"},
    {1301, "wsb"},
    {1302, "wsn"},
    {1303, "wsr"},
    {1304, "wsb_m1"},
    {1305, "wsb_m2"},
    {1306, "wsn_m1"},
    {1307, "wsn_m2"},
    {1308, "wsr_m1"},
    {1309, "wsr_m2"},
    {1310, "masgen"},
    {1311, "nucrat"},
    {1330, "temperature_m1"},
    {1331, "temperature_m2"},
}};

/// `(first id, prefix)` of the runs of 50 numbered variables: `y_00` to `y_49` and so on.
inline constexpr std::array<std::pair<std::int64_t, std::string_view>, 24> kFluentFamilies = {{
    {200, "y"},           {250, "y_m1"},
    {300, "y_m2"},        {350, "dr_surf"},
    {450, "dpms_y"},      {700, "uds"},
    {750, "uds_m1"},      {800, "uds_m2"},
    {850, "dpms_ds_y"},   {920, "dpms_ds_surface_species"},
    {1000, "y_mean"},     {1050, "y_rms"},
    {1200, "site_f"},     {1250, "crev_y"},
    {1350, "surf_f"},     {7700, "pb_disc"},
    {7750, "pb_disc_m1"}, {7800, "pb_disc_m2"},
    {7850, "pb_qmom"},    {7900, "pb_qmom_m1"},
    {7950, "pb_qmom_m2"}, {8000, "pb_smm"},
    {8050, "pb_smm_m1"},  {8100, "pb_smm_m2"},
}};

/// The name of data sub-section @p Id, `fluent:<id>` for one the table does not have.
inline std::string fluent_variable_name(std::int64_t Id) {
    for (const auto& [first, prefix] : kFluentFamilies) {
        if (Id >= first && Id < first + 50) {
            const std::int64_t k = Id - first;
            std::string name(prefix);
            name += k < 10 ? "_0" : "_";
            return name += std::to_string(k);
        }
    }
    const auto it =
        std::lower_bound(kFluentVariables.begin(), kFluentVariables.end(), Id,
                         [](const auto& rEntry, std::int64_t Key) { return rEntry.first < Key; });
    if (it != kFluentVariables.end() && it->first == Id)
        return std::string(it->second);
    return "fluent:" + std::to_string(Id);
}

/// The id of the variable named @p rName, 0 for one that has none.
inline std::int64_t fluent_variable_id(const std::string& rName) {
    for (const auto& [id, name] : kFluentVariables)
        if (name == rName)
            return id;
    for (const auto& [first, prefix] : kFluentFamilies)
        if (rName.size() == prefix.size() + 3 && rName.compare(0, prefix.size(), prefix) == 0)
            for (std::int64_t id = first; id < first + 50; ++id)
                if (fluent_variable_name(id) == rName)
                    return id;
    const std::string prefix = "fluent:";
    const std::string digits = rName.rfind(prefix, 0) == 0 ? rName.substr(prefix.size()) : "";
    if (digits.empty() || digits.size() > 9 || digits.front() == '0' ||
        digits.find_first_not_of("0123456789") != std::string::npos)
        return 0;
    return std::stoll(digits);
}

}  // namespace meshioplusplus::detail
