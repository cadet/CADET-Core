// =============================================================================
//  CADET
//  
//  Copyright © 2008-present: The CADET-Core Authors
//            Please see the AUTHORS.md file.
//  
//  All rights reserved. This program and the accompanying materials
//  are made available under the terms of the GNU Public License v3.0 (or, at
//  your option, any later version) which accompanies this distribution, and
//  is available at http://www.gnu.org/licenses/gpl.html
// =============================================================================

#include <catch.hpp>

#include "BindingModelTests.hpp"
#include "BindingModels.hpp"
#include "model/BindingModel.hpp"
#include "ParamIdUtil.hpp"

CADET_BINDINGTEST("LINEAR", "EXT_LINEAR", (1,1), (1,0,1), (1.0, 2.0, 0.0, 0.0), (1.0, 3.0, 2.0, 0.0, 0.0), \
	R"json( "LIN_KA": [1.0, 2.0],
	        "LIN_KD": [0.1, 0.2]
	)json", \
	R"json( "LIN_KA": [1.0, 3.0, 2.0],
	        "LIN_KD": [0.1, 0.3, 0.2]
	)json", \
	R"json( "EXT_LIN_KA": [0.0, 0.0],
	        "EXT_LIN_KA_T": [1.0, 2.0],
	        "EXT_LIN_KA_TT": [0.0, 0.0],
	        "EXT_LIN_KA_TTT": [0.0, 0.0],
	        "EXT_LIN_KD": [0.0, 0.0],
	        "EXT_LIN_KD_T": [0.1, 0.2],
	        "EXT_LIN_KD_TT": [0.0, 0.0],
	        "EXT_LIN_KD_TTT": [0.0, 0.0]
	)json", \
	R"json( "EXT_LIN_KA": [0.0, 0.0, 0.0],
	        "EXT_LIN_KA_T": [1.0, 3.0, 2.0],
	        "EXT_LIN_KA_TT": [0.0, 0.0, 0.0],
	        "EXT_LIN_KA_TTT": [0.0, 0.0, 0.0],
	        "EXT_LIN_KD": [0.0, 0.0, 0.0],
	        "EXT_LIN_KD_T": [0.1, 0.3, 0.2],
	        "EXT_LIN_KD_TT": [0.0, 0.0, 0.0],
	        "EXT_LIN_KD_TTT": [0.0, 0.0, 0.0]
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)

	CADET_BINDINGTEST("FREUNDLICH_LDF", "EXT_FREUNDLICH_LDF", (1, 1, 1, 1), (1, 0, 1, 1, 1), (1.0, 0.0, 2.0, -1e-4, 0.0, 0.0, 0.0, 0.0), (1.0, 3.0, 0.0, 2.0, -1e-4, 0.0, 0.0, 0.0, 0.0), \
		R"json( "FLDF_KKIN": [1.0, 1.0, 1.2, 2.0],
	        "FLDF_KF": [0.1, 0.3, 0.3, 0.2],
			"FLDF_N": [0.5, 1.0, 1.2, 0.8]
	)json", \
		R"json( "FLDF_KKIN": [1.0, 0.5, 1.0, 1.2, 2.0],
	        "FLDF_KF": [0.1, 0.3, 0.3, 0.3, 0.2],
			"FLDF_N": [0.5, 2.2, 1.0, 1.2, 0.8]
	)json", \
		R"json( "EXT_FLDF_KKIN": [0.0, 0.0, 0.0, 0.0],
	        "EXT_FLDF_KKIN_T": [1.0, 1.0, 1.2, 2.0],
	        "EXT_FLDF_KKIN_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_FLDF_KKIN_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_FLDF_KF": [0.0, 0.0, 0.0, 0.0],
	        "EXT_FLDF_KF_T": [0.1, 0.3, 0.3, 0.2],
	        "EXT_FLDF_KF_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_FLDF_KF_TTT": [0.0, 0.0, 0.0, 0.0],
			"EXT_FLDF_N": [0.0, 0.0, 0.0, 0.0],
	        "EXT_FLDF_N_T": [0.5, 1.0, 1.2, 0.8],
	        "EXT_FLDF_N_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_FLDF_N_TTT": [0.0, 0.0, 0.0, 0.0]
	)json", \
		R"json( "EXT_FLDF_KKIN": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_FLDF_KKIN_T": [1.0, 0.5, 1.0, 1.2, 2.0],
	        "EXT_FLDF_KKIN_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_FLDF_KKIN_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_FLDF_KF": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_FLDF_KF_T": [0.1, 0.3, 0.3, 0.3, 0.2],
	        "EXT_FLDF_KF_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_FLDF_KF_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
			"EXT_FLDF_N": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_FLDF_N_T": [0.5, 2.0, 1.0, 1.2, 0.8],
	        "EXT_FLDF_N_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_FLDF_N_TTT": [0.0, 0.0, 0.0, 0.0, 0.0]
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)

CADET_BINDINGTEST("MULTI_COMPONENT_LANGMUIR", "EXT_MULTI_COMPONENT_LANGMUIR", (1,1), (1,0,1), (1.0, 2.0, 0.0, 0.0), (1.0, 3.0, 2.0, 0.0, 0.0), \
	R"json( "MCL_KA": [1.14, 2.0],
	        "MCL_KD": [0.004, 0.008],
	        "MCL_QMAX": [4.88, 3.5]
	)json", \
	R"json( "MCL_KA": [1.14, 1.0, 2.0],
	        "MCL_KD": [0.004, 2.0, 0.008],
	        "MCL_QMAX": [4.88, 3.0, 3.5]
	)json", \
	R"json( "EXT_MCL_KA": [0.0, 0.0],
	        "EXT_MCL_KA_T": [1.14, 2.0],
	        "EXT_MCL_KA_TT": [0.0, 0.0],
	        "EXT_MCL_KA_TTT": [0.0, 0.0],
	        "EXT_MCL_KD": [0.0, 0.0],
	        "EXT_MCL_KD_T": [0.004, 0.008],
	        "EXT_MCL_KD_TT": [0.0, 0.0],
	        "EXT_MCL_KD_TTT": [0.0, 0.0],
	        "EXT_MCL_QMAX": [0.0, 0.0],
	        "EXT_MCL_QMAX_T": [4.88, 3.5],
	        "EXT_MCL_QMAX_TT": [0.0, 0.0],
	        "EXT_MCL_QMAX_TTT": [0.0, 0.0]
	)json", \
	R"json( "EXT_MCL_KA": [0.0, 0.0, 0.0],
	        "EXT_MCL_KA_T": [1.14, 1.0, 2.0],
	        "EXT_MCL_KA_TT": [0.0, 0.0, 0.0],
	        "EXT_MCL_KA_TTT": [0.0, 0.0, 0.0],
	        "EXT_MCL_KD": [0.0, 0.0, 0.0],
	        "EXT_MCL_KD_T": [0.004, 2.0, 0.008],
	        "EXT_MCL_KD_TT": [0.0, 0.0, 0.0],
	        "EXT_MCL_KD_TTT": [0.0, 0.0, 0.0],
	        "EXT_MCL_QMAX": [0.0, 0.0, 0.0],
	        "EXT_MCL_QMAX_T": [4.88, 3.0, 3.5],
	        "EXT_MCL_QMAX_TT": [0.0, 0.0, 0.0],
	        "EXT_MCL_QMAX_TTT": [0.0, 0.0, 0.0]
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)

  CADET_BINDINGTEST("MULTI_COMPONENT_LANGMUIR_LDF", "EXT_MULTI_COMPONENT_LANGMUIR_LDF", (1, 1), (1, 0, 1), (1.0, 2.0, 0.0, 0.0), (1.0, 3.0, 2.0, 0.0, 0.0), \
		R"json( "MCLLDF_KEQ": [1.14, 2.0],
	        "MCLLDF_KKIN": [0.004, 0.008],
	        "MCLLDF_QMAX": [4.88, 3.5]
	)json", \
		R"json( "MCLLDF_KEQ": [1.14, 1.0, 2.0],
	        "MCLLDF_KKIN": [0.004, 2.0, 0.008],
	        "MCLLDF_QMAX": [4.88, 3.0, 3.5]
	)json", \
		R"json( "EXT_MCLLDF_KEQ": [0.0, 0.0],
	        "EXT_MCLLDF_KEQ_T": [1.14, 2.0],
	        "EXT_MCLLDF_KEQ_TT": [0.0, 0.0],
	        "EXT_MCLLDF_KEQ_TTT": [0.0, 0.0],
	        "EXT_MCLLDF_KKIN": [0.0, 0.0],
	        "EXT_MCLLDF_KKIN_T": [0.004, 0.008],
	        "EXT_MCLLDF_KKIN_TT": [0.0, 0.0],
	        "EXT_MCLLDF_KKIN_TTT": [0.0, 0.0],
	        "EXT_MCLLDF_QMAX": [0.0, 0.0],
	        "EXT_MCLLDF_QMAX_T": [4.88, 3.5],
	        "EXT_MCLLDF_QMAX_TT": [0.0, 0.0],
	        "EXT_MCLLDF_QMAX_TTT": [0.0, 0.0]
	)json", \
		R"json( "EXT_MCLLDF_KEQ": [0.0, 0.0, 0.0],
	        "EXT_MCLLDF_KEQ_T": [1.14, 1.0, 2.0],
	        "EXT_MCLLDF_KEQ_TT": [0.0, 0.0, 0.0],
	        "EXT_MCLLDF_KEQ_TTT": [0.0, 0.0, 0.0],
	        "EXT_MCLLDF_KKIN": [0.0, 0.0, 0.0],
	        "EXT_MCLLDF_KKIN_T": [0.004, 2.0, 0.008],
	        "EXT_MCLLDF_KKIN_TT": [0.0, 0.0, 0.0],
	        "EXT_MCLLDF_KKIN_TTT": [0.0, 0.0, 0.0],
	        "EXT_MCLLDF_QMAX": [0.0, 0.0, 0.0],
	        "EXT_MCLLDF_QMAX_T": [4.88, 3.0, 3.5],
	        "EXT_MCLLDF_QMAX_TT": [0.0, 0.0, 0.0],
	        "EXT_MCLLDF_QMAX_TTT": [0.0, 0.0, 0.0]
	)json", \
		1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)

  CADET_BINDINGTEST("MULTI_COMPONENT_LANGMUIR_LDF_LIQUID_PHASE", "EXT_MULTI_COMPONENT_LANGMUIR_LDF_LIQUID_PHASE", (1, 1), (1, 0, 1), (1.0, 2.0, 0.0, 0.0), (1.0, 3.0, 2.0, 0.0, 0.0), \
		R"json( "MCLLDFC_KEQ": [1.14, 2.0],
	        "MCLLDFC_KKIN": [0.004, 0.008],
	        "MCLLDFC_QMAX": [4.88, 3.5]
	)json", \
		R"json( "MCLLDFC_KEQ": [1.14, 1.0, 2.0],
	        "MCLLDFC_KKIN": [0.004, 2.0, 0.008],
	        "MCLLDFC_QMAX": [4.88, 3.0, 3.5]
	)json", \
		R"json( "EXT_MCLLDFC_KEQ": [0.0, 0.0],
	        "EXT_MCLLDFC_KEQ_T": [1.14, 2.0],
	        "EXT_MCLLDFC_KEQ_TT": [0.0, 0.0],
	        "EXT_MCLLDFC_KEQ_TTT": [0.0, 0.0],
	        "EXT_MCLLDFC_KKIN": [0.0, 0.0],
	        "EXT_MCLLDFC_KKIN_T": [0.004, 0.008],
	        "EXT_MCLLDFC_KKIN_TT": [0.0, 0.0],
	        "EXT_MCLLDFC_KKIN_TTT": [0.0, 0.0],
	        "EXT_MCLLDFC_QMAX": [0.0, 0.0],
	        "EXT_MCLLDFC_QMAX_T": [4.88, 3.5],
	        "EXT_MCLLDFC_QMAX_TT": [0.0, 0.0],
	        "EXT_MCLLDFC_QMAX_TTT": [0.0, 0.0]
	)json", \
		R"json( "EXT_MCLLDFC_KEQ": [0.0, 0.0, 0.0],
	        "EXT_MCLLDFC_KEQ_T": [1.14, 1.0, 2.0],
	        "EXT_MCLLDFC_KEQ_TT": [0.0, 0.0, 0.0],
	        "EXT_MCLLDFC_KEQ_TTT": [0.0, 0.0, 0.0],
	        "EXT_MCLLDFC_KKIN": [0.0, 0.0, 0.0],
	        "EXT_MCLLDFC_KKIN_T": [0.004, 2.0, 0.008],
	        "EXT_MCLLDFC_KKIN_TT": [0.0, 0.0, 0.0],
	        "EXT_MCLLDFC_KKIN_TTT": [0.0, 0.0, 0.0],
	        "EXT_MCLLDFC_QMAX": [0.0, 0.0, 0.0],
	        "EXT_MCLLDFC_QMAX_T": [4.88, 3.0, 3.5],
	        "EXT_MCLLDFC_QMAX_TT": [0.0, 0.0, 0.0],
	        "EXT_MCLLDFC_QMAX_TTT": [0.0, 0.0, 0.0]
	)json", \
		1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)

CADET_BINDINGTEST("MULTI_COMPONENT_ANTILANGMUIR", "EXT_MULTI_COMPONENT_ANTILANGMUIR", (1,1), (1,0,1), (1.0, 2.0, 0.0, 0.0), (1.0, 3.0, 2.0, 0.0, 0.0), \
	R"json( "MCAL_KA": [1.14, 2.0],
	        "MCAL_KD": [0.004, 0.008],
	        "MCAL_QMAX": [4.88, 3.5],
	        "MCAL_ANTILANGMUIR": [1.0, -1.0]
	)json", \
	R"json( "MCAL_KA": [1.14, 1.0, 2.0],
	        "MCAL_KD": [0.004, 2.0, 0.008],
	        "MCAL_QMAX": [4.88, 3.0, 3.5],
	        "MCAL_ANTILANGMUIR": [1.0, 0.0, -1.0]
	)json", \
	R"json( "EXT_MCAL_KA": [0.0, 0.0],
	        "EXT_MCAL_KA_T": [1.14, 2.0],
	        "EXT_MCAL_KA_TT": [0.0, 0.0],
	        "EXT_MCAL_KA_TTT": [0.0, 0.0],
	        "EXT_MCAL_KD": [0.0, 0.0],
	        "EXT_MCAL_KD_T": [0.004, 0.008],
	        "EXT_MCAL_KD_TT": [0.0, 0.0],
	        "EXT_MCAL_KD_TTT": [0.0, 0.0],
	        "EXT_MCAL_QMAX": [0.0, 0.0],
	        "EXT_MCAL_QMAX_T": [4.88, 3.5],
	        "EXT_MCAL_QMAX_TT": [0.0, 0.0],
	        "EXT_MCAL_QMAX_TTT": [0.0, 0.0],
	        "EXT_MCAL_ANTILANGMUIR": [1.0, -1.0],
	        "EXT_MCAL_ANTILANGMUIR_T": [0.0, 0.0],
	        "EXT_MCAL_ANTILANGMUIR_TT": [0.0, 0.0],
	        "EXT_MCAL_ANTILANGMUIR_TTT": [0.0, 0.0]
	)json", \
	R"json( "EXT_MCAL_KA": [0.0, 0.0, 0.0],
	        "EXT_MCAL_KA_T": [1.14, 1.0, 2.0],
	        "EXT_MCAL_KA_TT": [0.0, 0.0, 0.0],
	        "EXT_MCAL_KA_TTT": [0.0, 0.0, 0.0],
	        "EXT_MCAL_KD": [0.0, 0.0, 0.0],
	        "EXT_MCAL_KD_T": [0.004, 2.0, 0.008],
	        "EXT_MCAL_KD_TT": [0.0, 0.0, 0.0],
	        "EXT_MCAL_KD_TTT": [0.0, 0.0, 0.0],
	        "EXT_MCAL_QMAX": [0.0, 0.0, 0.0],
	        "EXT_MCAL_QMAX_T": [4.88, 3.0, 3.5],
	        "EXT_MCAL_QMAX_TT": [0.0, 0.0, 0.0],
	        "EXT_MCAL_QMAX_TTT": [0.0, 0.0, 0.0],
	        "EXT_MCAL_ANTILANGMUIR": [1.0, 0.0, -1.0],
	        "EXT_MCAL_ANTILANGMUIR_T": [0.0, 0.0, 0.0],
	        "EXT_MCAL_ANTILANGMUIR_TT": [0.0, 0.0, 0.0],
	        "EXT_MCAL_ANTILANGMUIR_TTT": [0.0, 0.0, 0.0]
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)


CADET_BINDINGTEST("MOBILE_PHASE_MODULATOR", "EXT_MOBILE_PHASE_MODULATOR", (1,1,1), (1,1,0,1), (1.2, 1.5, 2.0, 0.5, 1.5, 1.8), (1.2, 1.5, 1.0, 2.0, 0.5, 1.5, 1.8), \
	R"json( "MPM_KA": [0.0, 1.14, 2.0],
	        "MPM_KD": [0.0, 0.004, 0.008],
	        "MPM_QMAX": [0.0, 4.88, 3.5],
	        "MPM_GAMMA": [0.0, 0.5, -1.0],
	        "MPM_BETA": [0.0, 1.5, 2.0],
			"MPM_LINEAR_THRESHOLD": 1e-10
	)json", \
	R"json( "MPM_KA": [0.0, 1.14, 1.0, 2.0],
	        "MPM_KD": [0.0, 0.004, 2.0, 0.008],
	        "MPM_QMAX": [0.0, 4.88, 3.0, 3.5],
	        "MPM_GAMMA": [0.0, 0.5, 0.0, -1.0],
	        "MPM_BETA": [0.0, 1.5, 0.0, 2.0],
			"MPM_LINEAR_THRESHOLD": 1e-10
	)json", \
	R"json( "EXT_MPM_KA": [0.0, 0.0, 0.0],
	        "EXT_MPM_KA_T": [0.0, 1.14, 2.0],
	        "EXT_MPM_KA_TT": [0.0, 0.0, 0.0],
	        "EXT_MPM_KA_TTT": [0.0, 0.0, 0.0],
	        "EXT_MPM_KD": [0.0, 0.0, 0.0],
	        "EXT_MPM_KD_T": [0.0, 0.004, 0.008],
	        "EXT_MPM_KD_TT": [0.0, 0.0, 0.0],
	        "EXT_MPM_KD_TTT": [0.0, 0.0, 0.0],
	        "EXT_MPM_QMAX": [0.0, 0.0, 0.0],
	        "EXT_MPM_QMAX_T": [0.0, 4.88, 3.5],
	        "EXT_MPM_QMAX_TT": [0.0, 0.0, 0.0],
	        "EXT_MPM_QMAX_TTT": [0.0, 0.0, 0.0],
	        "EXT_MPM_GAMMA": [0.0, 0.0, 0.0],
	        "EXT_MPM_GAMMA_T": [0.0, 0.5, -1.0],
	        "EXT_MPM_GAMMA_TT": [0.0, 0.0, 0.0],
	        "EXT_MPM_GAMMA_TTT": [0.0, 0.0, 0.0],
	        "EXT_MPM_BETA": [0.0, 0.0, 0.0],
	        "EXT_MPM_BETA_T": [0.0, 1.5, 2.0],
	        "EXT_MPM_BETA_TT": [0.0, 0.0, 0.0],
	        "EXT_MPM_BETA_TTT": [0.0, 0.0, 0.0],
			"MPM_LINEAR_THRESHOLD": 1e-10
	)json", \
	R"json( "EXT_MPM_KA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_KA_T": [0.0, 1.14, 1.0, 2.0],
	        "EXT_MPM_KA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_KA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_KD_T": [0.0, 0.004, 2.0, 0.008],
	        "EXT_MPM_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_QMAX": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_QMAX_T": [0.0, 4.88, 3.0, 3.5],
	        "EXT_MPM_QMAX_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_QMAX_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_GAMMA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_GAMMA_T": [0.0, 0.5, 0.0, -1.0],
	        "EXT_MPM_GAMMA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_GAMMA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_BETA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_BETA_T": [0.0, 1.5, 0.0, 2.0],
	        "EXT_MPM_BETA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_BETA_TTT": [0.0, 0.0, 0.0, 0.0],
			"MPM_LINEAR_THRESHOLD": 1e-10
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)
	
	CADET_BINDINGTEST_MULTI("MOBILE_PHASE_MODULATOR", "EXT_MOBILE_PHASE_MODULATOR", "_NEGATIVE", (1, 1, 1), (1, 1, 0, 1), (-1e-11, 1.5, 2.0, 0.5, 1.5, 1.8), (-1e-11, 1.5, 0.5, 2.0, 0.5, 1.5, 1.8), \
	R"json( "MPM_KA": [0.0, 1.14, 2.0],
	        "MPM_KD": [0.0, 0.004, 0.008],
	        "MPM_QMAX": [0.0, 4.88, 3.5],
	        "MPM_GAMMA": [0.0, 0.5, -1.0],
	        "MPM_BETA": [0.0, 1.5, 2.0],
			"MPM_LINEAR_THRESHOLD": 1e-10
	)json", \
	R"json( "MPM_KA": [0.0, 1.14, 1.0, 2.0],
	        "MPM_KD": [0.0, 0.004, 2.0, 0.008],
	        "MPM_QMAX": [0.0, 4.88, 3.0, 3.5],
	        "MPM_GAMMA": [0.0, 0.5, 0.0, -1.0],
	        "MPM_BETA": [0.0, 1.5, 0.0, 2.0],
			"MPM_LINEAR_THRESHOLD": 1e-10
	)json", \
	R"json( "EXT_MPM_KA": [0.0, 0.0, 0.0],
	        "EXT_MPM_KA_T": [0.0, 1.14, 2.0],
	        "EXT_MPM_KA_TT": [0.0, 0.0, 0.0],
	        "EXT_MPM_KA_TTT": [0.0, 0.0, 0.0],
	        "EXT_MPM_KD": [0.0, 0.0, 0.0],
	        "EXT_MPM_KD_T": [0.0, 0.004, 0.008],
	        "EXT_MPM_KD_TT": [0.0, 0.0, 0.0],
	        "EXT_MPM_KD_TTT": [0.0, 0.0, 0.0],
	        "EXT_MPM_QMAX": [0.0, 0.0, 0.0],
	        "EXT_MPM_QMAX_T": [0.0, 4.88, 3.5],
	        "EXT_MPM_QMAX_TT": [0.0, 0.0, 0.0],
	        "EXT_MPM_QMAX_TTT": [0.0, 0.0, 0.0],
	        "EXT_MPM_GAMMA": [0.0, 0.0, 0.0],
	        "EXT_MPM_GAMMA_T": [0.0, 0.5, -1.0],
	        "EXT_MPM_GAMMA_TT": [0.0, 0.0, 0.0],
	        "EXT_MPM_GAMMA_TTT": [0.0, 0.0, 0.0],
	        "EXT_MPM_BETA": [0.0, 0.0, 0.0],
	        "EXT_MPM_BETA_T": [0.0, 1.5, 2.0],
	        "EXT_MPM_BETA_TT": [0.0, 0.0, 0.0],
	        "EXT_MPM_BETA_TTT": [0.0, 0.0, 0.0],
			"MPM_LINEAR_THRESHOLD": 1e-10
	)json", \
	R"json( "EXT_MPM_KA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_KA_T": [0.0, 1.14, 1.0, 2.0],
	        "EXT_MPM_KA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_KA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_KD_T": [0.0, 0.004, 2.0, 0.008],
	        "EXT_MPM_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_QMAX": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_QMAX_T": [0.0, 4.88, 3.0, 3.5],
	        "EXT_MPM_QMAX_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_QMAX_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_GAMMA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_GAMMA_T": [0.0, 0.5, 0.0, -1.0],
	        "EXT_MPM_GAMMA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_GAMMA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_BETA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_BETA_T": [0.0, 1.5, 0.0, 2.0],
	        "EXT_MPM_BETA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MPM_BETA_TTT": [0.0, 0.0, 0.0, 0.0],
			"MPM_LINEAR_THRESHOLD": 1e-10
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)


CADET_BINDINGTEST_MULTI("EXTENDED_MOBILE_PHASE_MODULATOR", "EXT_EXTENDED_MOBILE_PHASE_MODULATOR", " all linear", (1,1,1), (1,1,0,1), (1.2, 1.5, 2.0, 0.5, 1.5, 1.8), (1.2, 1.5, 0.0, 2.0, 0.5, 1.5, 1.8), \
	R"json( "EMPM_KA": [0.0, 1.14, 2.0],
	        "EMPM_KD": [0.0, 0.004, 0.008],
	        "EMPM_QMAX": [0.0, 4.88, 3.5],
	        "EMPM_GAMMA": [0.0, 0.5, -1.0],
	        "EMPM_BETA": [0.0, 1.5, 2.0],
	        "EMPM_COMP_MODE": [1,1,1]
	)json", \
	R"json( "EMPM_KA": [0.0, 1.14, 1.0, 2.0],
	        "EMPM_KD": [0.0, 0.004, 2.0, 0.008],
	        "EMPM_QMAX": [0.0, 4.88, 3.0, 3.5],
	        "EMPM_GAMMA": [0.0, 0.5, 0.0, -1.0],
	        "EMPM_BETA": [0.0, 1.5, 0.0, 2.0],
	        "EMPM_COMP_MODE": [1,1,1,1]
	)json", \
	R"json( "EXT_EMPM_KA": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_T": [0.0, 1.14, 2.0],
	        "EXT_EMPM_KA_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KD": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_T": [0.0, 0.004, 0.008],
	        "EXT_EMPM_KD_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX": [0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_T": [0.0, 4.88, 3.5],
	        "EXT_EMPM_QMAX_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA": [0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_T": [0.0, 0.5, -1.0],
	        "EXT_EMPM_GAMMA_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA": [0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_T": [0.0, 1.5, 2.0],
	        "EXT_EMPM_BETA_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_TTT": [0.0, 0.0, 0.0],
	        "EMPM_COMP_MODE": [1,1,1]
	)json", \
	R"json( "EXT_EMPM_KA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_T": [0.0, 1.14, 1.0, 2.0],
	        "EXT_EMPM_KA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_T": [0.0, 0.004, 2.0, 0.008],
	        "EXT_EMPM_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_T": [0.0, 4.88, 3.0, 3.5],
	        "EXT_EMPM_QMAX_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_T": [0.0, 0.5, 0.0, -1.0],
	        "EXT_EMPM_GAMMA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_T": [0.0, 1.5, 0.0, 2.0],
	        "EXT_EMPM_BETA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EMPM_COMP_MODE": [1,1,1,1]
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)


CADET_BINDINGTEST_MULTI("EXTENDED_MOBILE_PHASE_MODULATOR", "EXT_EXTENDED_MOBILE_PHASE_MODULATOR", " all Langmuir", (1,1,1), (1,1,0,1), (1.2, 1.5, 2.0, 0.5, 1.5, 1.8), (1.2, 1.5, 0.0, 2.0, 0.5, 1.5, 1.8), \
	R"json( "EMPM_KA": [1.6, 1.14, 2.0],
	        "EMPM_KD": [0.006, 0.004, 0.008],
	        "EMPM_QMAX": [1.0, 4.88, 3.5],
	        "EMPM_GAMMA": [1.5, 0.5, -1.0],
	        "EMPM_BETA": [0.8, 1.5, 2.0],
	        "EMPM_COMP_MODE": [2,2,2]
	)json", \
	R"json( "EMPM_KA": [1.6, 1.14, 1.0, 2.0],
	        "EMPM_KD": [0.006, 0.004, 2.0, 0.008],
	        "EMPM_QMAX": [1.0, 4.88, 3.0, 3.5],
	        "EMPM_GAMMA": [1.5, 0.5, 0.0, -1.0],
	        "EMPM_BETA": [0.8, 1.5, 0.0, 2.0],
	        "EMPM_COMP_MODE": [2,2,2,2]
	)json", \
	R"json( "EXT_EMPM_KA": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_T": [1.6, 1.14, 2.0],
	        "EXT_EMPM_KA_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KD": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_T": [0.006, 0.004, 0.008],
	        "EXT_EMPM_KD_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX": [0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_T": [1.0, 4.88, 3.5],
	        "EXT_EMPM_QMAX_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA": [0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_T": [1.5, 0.5, -1.0],
	        "EXT_EMPM_GAMMA_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA": [0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_T": [0.8, 1.5, 2.0],
	        "EXT_EMPM_BETA_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_TTT": [0.0, 0.0, 0.0],
	        "EMPM_COMP_MODE": [2,2,2]
	)json", \
	R"json( "EXT_EMPM_KA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_T": [1.6, 1.14, 1.0, 2.0],
	        "EXT_EMPM_KA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_T": [0.006, 0.004, 2.0, 0.008],
	        "EXT_EMPM_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_T": [1.0, 4.88, 3.0, 3.5],
	        "EXT_EMPM_QMAX_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_T": [1.5, 0.5, 0.0, -1.0],
	        "EXT_EMPM_GAMMA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_T": [0.8, 1.5, 0.0, 2.0],
	        "EXT_EMPM_BETA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EMPM_COMP_MODE": [2,2,2,2]
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)


CADET_BINDINGTEST_MULTI("EXTENDED_MOBILE_PHASE_MODULATOR", "EXT_EXTENDED_MOBILE_PHASE_MODULATOR", " mixed", (1,1,1), (1,1,0,1), (1.2, 1.5, 2.0, 0.5, 1.5, 1.8), (1.2, 1.5, 0.0, 2.0, 0.5, 1.5, 1.8), \
	R"json( "EMPM_KA": [1.6, 1.14, 2.0],
	        "EMPM_KD": [0.006, 0.004, 0.008],
	        "EMPM_QMAX": [1.0, 4.88, 3.5],
	        "EMPM_GAMMA": [1.5, 0.5, -1.0],
	        "EMPM_BETA": [0.8, 1.5, 2.0],
	        "EMPM_COMP_MODE": [2,1,2]
	)json", \
	R"json( "EMPM_KA": [1.6, 1.14, 1.0, 2.0],
	        "EMPM_KD": [0.006, 0.004, 2.0, 0.008],
	        "EMPM_QMAX": [1.0, 4.88, 3.0, 3.5],
	        "EMPM_GAMMA": [1.5, 0.5, 0.0, -1.0],
	        "EMPM_BETA": [0.8, 1.5, 0.0, 2.0],
	        "EMPM_COMP_MODE": [2,1,2,2]
	)json", \
	R"json( "EXT_EMPM_KA": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_T": [1.6, 1.14, 2.0],
	        "EXT_EMPM_KA_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KD": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_T": [0.006, 0.004, 0.008],
	        "EXT_EMPM_KD_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX": [0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_T": [1.0, 4.88, 3.5],
	        "EXT_EMPM_QMAX_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA": [0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_T": [1.5, 0.5, -1.0],
	        "EXT_EMPM_GAMMA_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA": [0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_T": [0.8, 1.5, 2.0],
	        "EXT_EMPM_BETA_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_TTT": [0.0, 0.0, 0.0],
	        "EMPM_COMP_MODE": [2,1,2]
	)json", \
	R"json( "EXT_EMPM_KA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_T": [1.6, 1.14, 1.0, 2.0],
	        "EXT_EMPM_KA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_T": [0.006, 0.004, 2.0, 0.008],
	        "EXT_EMPM_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_T": [1.0, 4.88, 3.0, 3.5],
	        "EXT_EMPM_QMAX_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_T": [1.5, 0.5, 0.0, -1.0],
	        "EXT_EMPM_GAMMA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_T": [0.8, 1.5, 0.0, 2.0],
	        "EXT_EMPM_BETA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EMPM_COMP_MODE": [2,1,2,2]
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)


CADET_BINDINGTEST_MULTI("EXTENDED_MOBILE_PHASE_MODULATOR", "EXT_EXTENDED_MOBILE_PHASE_MODULATOR", " Langmuir modified", (1,1,1), (1,1,0,1), (1.2, 1.5, 2.0, 0.5, 1.5, 1.8), (1.2, 1.5, 0.0, 2.0, 0.5, 1.5, 1.8), \
	R"json( "EMPM_KA": [1.6, 1.14, 2.0],
	        "EMPM_KD": [0.006, 0.004, 0.008],
	        "EMPM_QMAX": [1.0, 4.88, 3.5],
	        "EMPM_GAMMA": [1.5, 0.5, -1.0],
	        "EMPM_BETA": [0.8, 1.5, 2.0],
	        "EMPM_COMP_MODE": [2,2,0]
	)json", \
	R"json( "EMPM_KA": [1.6, 1.14, 1.0, 2.0],
	        "EMPM_KD": [0.006, 0.004, 2.0, 0.008],
	        "EMPM_QMAX": [1.0, 4.88, 3.0, 3.5],
	        "EMPM_GAMMA": [1.5, 0.5, 0.0, -1.0],
	        "EMPM_BETA": [0.8, 1.5, 0.0, 2.0],
	        "EMPM_COMP_MODE": [2,2,2,0]
	)json", \
	R"json( "EXT_EMPM_KA": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_T": [1.6, 1.14, 2.0],
	        "EXT_EMPM_KA_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KD": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_T": [0.006, 0.004, 0.008],
	        "EXT_EMPM_KD_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX": [0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_T": [1.0, 4.88, 3.5],
	        "EXT_EMPM_QMAX_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA": [0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_T": [1.5, 0.5, -1.0],
	        "EXT_EMPM_GAMMA_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA": [0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_T": [0.8, 1.5, 2.0],
	        "EXT_EMPM_BETA_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_TTT": [0.0, 0.0, 0.0],
	        "EMPM_COMP_MODE": [2,2,0]
	)json", \
	R"json( "EXT_EMPM_KA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_T": [1.6, 1.14, 1.0, 2.0],
	        "EXT_EMPM_KA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_T": [0.006, 0.004, 2.0, 0.008],
	        "EXT_EMPM_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_T": [1.0, 4.88, 3.0, 3.5],
	        "EXT_EMPM_QMAX_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_T": [1.5, 0.5, 0.0, -1.0],
	        "EXT_EMPM_GAMMA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_T": [0.8, 1.5, 0.0, 2.0],
	        "EXT_EMPM_BETA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EMPM_COMP_MODE": [2,2,2,0]
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)


CADET_BINDINGTEST_MULTI("EXTENDED_MOBILE_PHASE_MODULATOR", "EXT_EXTENDED_MOBILE_PHASE_MODULATOR", " mixed modified", (1,1,1), (1,1,0,1), (1.2, 1.5, 2.0, 0.5, 1.5, 1.8), (1.2, 1.5, 0.0, 2.0, 0.5, 1.5, 1.8), \
	R"json( "EMPM_KA": [1.6, 1.14, 2.0],
	        "EMPM_KD": [0.006, 0.004, 0.008],
	        "EMPM_QMAX": [1.0, 4.88, 3.5],
	        "EMPM_GAMMA": [1.5, 0.5, -1.0],
	        "EMPM_BETA": [0.8, 1.5, 2.0],
	        "EMPM_COMP_MODE": [2,1,0]
	)json", \
	R"json( "EMPM_KA": [1.6, 1.14, 1.0, 2.0],
	        "EMPM_KD": [0.006, 0.004, 2.0, 0.008],
	        "EMPM_QMAX": [1.0, 4.88, 3.0, 3.5],
	        "EMPM_GAMMA": [1.5, 0.5, 0.0, -1.0],
	        "EMPM_BETA": [0.8, 1.5, 0.0, 2.0],
	        "EMPM_COMP_MODE": [2,1,2,0]
	)json", \
	R"json( "EXT_EMPM_KA": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_T": [1.6, 1.14, 2.0],
	        "EXT_EMPM_KA_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KD": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_T": [0.006, 0.004, 0.008],
	        "EXT_EMPM_KD_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX": [0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_T": [1.0, 4.88, 3.5],
	        "EXT_EMPM_QMAX_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA": [0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_T": [1.5, 0.5, -1.0],
	        "EXT_EMPM_GAMMA_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_TTT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA": [0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_T": [0.8, 1.5, 2.0],
	        "EXT_EMPM_BETA_TT": [0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_TTT": [0.0, 0.0, 0.0],
	        "EMPM_COMP_MODE": [2,1,0]
	)json", \
	R"json( "EXT_EMPM_KA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_T": [1.6, 1.14, 1.0, 2.0],
	        "EXT_EMPM_KA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_T": [0.006, 0.004, 2.0, 0.008],
	        "EXT_EMPM_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_T": [1.0, 4.88, 3.0, 3.5],
	        "EXT_EMPM_QMAX_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_QMAX_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_T": [1.5, 0.5, 0.0, -1.0],
	        "EXT_EMPM_GAMMA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_GAMMA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_T": [0.8, 1.5, 0.0, 2.0],
	        "EXT_EMPM_BETA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_EMPM_BETA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EMPM_COMP_MODE": [2,1,2,0]
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)


CADET_BINDINGTEST("KUMAR_MULTI_COMPONENT_LANGMUIR", "EXT_KUMAR_MULTI_COMPONENT_LANGMUIR", (0,1,1), (0,1,0,1), (1.2, 1.5, 2.0, 0.75, 1.5), (1.2, 1.5, 0.0, 2.0, 0.75, 1.5), \
	R"json( "KMCL_KA": [0.0, 1.14, 2.0],
	        "KMCL_KD": [0.0, 0.004, 0.008],
	        "KMCL_QMAX": [0.0, 4.88, 3.5],
	        "KMCL_TEMP": 0.5,
	        "KMCL_NU": [0.0, 1.2, 2.2],
	        "KMCL_KACT": [0.0, 1.5, 2.0]
	)json", \
	R"json( "KMCL_KA": [0.0, 1.14, 1.0, 2.0],
	        "KMCL_KD": [0.0, 0.004, 2.0, 0.008],
	        "KMCL_QMAX": [0.0, 4.88, 3.0, 3.5],
	        "KMCL_TEMP": 0.5,
	        "KMCL_NU": [0.0, 1.2, 0.0, 2.2],
	        "KMCL_KACT": [0.0, 1.5, 0.0, 2.0]
	)json", \
	R"json( "EXT_KMCL_KA": [0.0, 0.0, 0.0],
	        "EXT_KMCL_KA_T": [0.0, 1.14, 2.0],
	        "EXT_KMCL_KA_TT": [0.0, 0.0, 0.0],
	        "EXT_KMCL_KA_TTT": [0.0, 0.0, 0.0],
	        "EXT_KMCL_KD": [0.0, 0.0, 0.0],
	        "EXT_KMCL_KD_T": [0.0, 0.004, 0.008],
	        "EXT_KMCL_KD_TT": [0.0, 0.0, 0.0],
	        "EXT_KMCL_KD_TTT": [0.0, 0.0, 0.0],
	        "EXT_KMCL_TEMP": 0.0,
	        "EXT_KMCL_TEMP_T": 0.5,
	        "EXT_KMCL_TEMP_TT": 0.0,
	        "EXT_KMCL_TEMP_TTT": 0.0,
	        "EXT_KMCL_QMAX": [0.0, 0.0, 0.0],
	        "EXT_KMCL_QMAX_T": [0.0, 4.88, 3.5],
	        "EXT_KMCL_QMAX_TT": [0.0, 0.0, 0.0],
	        "EXT_KMCL_QMAX_TTT": [0.0, 0.0, 0.0],
	        "EXT_KMCL_NU": [0.0, 0.0, 0.0],
	        "EXT_KMCL_NU_T": [0.0, 1.2, 2.2],
	        "EXT_KMCL_NU_TT": [0.0, 0.0, 0.0],
	        "EXT_KMCL_NU_TTT": [0.0, 0.0, 0.0],
	        "EXT_KMCL_KACT": [0.0, 0.0, 0.0],
	        "EXT_KMCL_KACT_T": [0.0, 1.5, 2.0],
	        "EXT_KMCL_KACT_TT": [0.0, 0.0, 0.0],
	        "EXT_KMCL_KACT_TTT": [0.0, 0.0, 0.0]
	)json", \
	R"json( "EXT_KMCL_KA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_KMCL_KA_T": [0.0, 1.14, 1.0, 2.0],
	        "EXT_KMCL_KA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_KMCL_KA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_KMCL_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_KMCL_KD_T": [0.0, 0.004, 2.0, 0.008],
	        "EXT_KMCL_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_KMCL_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_KMCL_QMAX": [0.0, 0.0, 0.0, 0.0],
	        "EXT_KMCL_QMAX_T": [0.0, 4.88, 3.0, 3.5],
	        "EXT_KMCL_QMAX_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_KMCL_QMAX_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_KMCL_TEMP": 0.0,
	        "EXT_KMCL_TEMP_T": 0.5,
	        "EXT_KMCL_TEMP_TT": 0.0,
	        "EXT_KMCL_TEMP_TTT": 0.0,
	        "EXT_KMCL_NU": [0.0, 0.0, 0.0, 0.0],
	        "EXT_KMCL_NU_T": [0.0, 1.2, 0.0, 2.2],
	        "EXT_KMCL_NU_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_KMCL_NU_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_KMCL_KACT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_KMCL_KACT_T": [0.0, 1.5, 0.0, 2.0],
	        "EXT_KMCL_KACT_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_KMCL_KACT_TTT": [0.0, 0.0, 0.0, 0.0]
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_USED, CADET_DONT_COMPARE_BINDING_VS_NONBINDING)
// Note that we cannot enable binding vs non-binding test since the first component has to be non-binding,
// the liquid phase component matters in the Jacobian is not a column to ignore.


CADET_BINDINGTEST_ALLBINDING("MULTI_COMPONENT_BILANGMUIR", "EXT_MULTI_COMPONENT_BILANGMUIR", (2,2), (1.0, 2.0, 0.0, 0.0, 0.0, 0.0), \
	R"json( "MCBL_KA": [1.14, 2.0, 2.28, 4.0],
	        "MCBL_KD": [0.004, 0.008, 0.002, 0.003],
	        "MCBL_QMAX": [4.88, 3.5, 3.88, 2.5]
	)json", \
	R"json( "EXT_MCBL_KA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCBL_KA_T": [1.14, 2.0, 2.28, 4.0],
	        "EXT_MCBL_KA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCBL_KA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCBL_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCBL_KD_T": [0.004, 0.008, 0.002, 0.003],
	        "EXT_MCBL_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCBL_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCBL_QMAX": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCBL_QMAX_T": [4.88, 3.5, 3.88, 2.5],
	        "EXT_MCBL_QMAX_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCBL_QMAX_TTT": [0.0, 0.0, 0.0, 0.0]
	)json", \
	1e-10, 1e-10)
CADET_BINDINGTEST_ALLBINDING("MULTI_COMPONENT_BILANGMUIR_LDF", "EXT_MULTI_COMPONENT_BILANGMUIR_LDF", (2, 2), (1.0, 2.0, 0.0, 0.0, 0.0, 0.0), \
		R"json( "MCBLLDF_KEQ": [1.14, 2.0, 2.28, 4.0],
	        "MCBLLDF_KKIN": [0.004, 0.008, 0.002, 0.003],
	        "MCBLLDF_QMAX": [4.88, 3.5, 3.88, 2.5]
	)json", \
		R"json( "EXT_MCBLLDF_KEQ": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCBLLDF_KEQ_T": [1.14, 2.0, 2.28, 4.0],
	        "EXT_MCBLLDF_KEQ_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCBLLDF_KEQ_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCBLLDF_KKIN": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCBLLDF_KKIN_T": [0.004, 0.008, 0.002, 0.003],
	        "EXT_MCBLLDF_KKIN_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCBLLDF_KKIN_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCBLLDF_QMAX": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCBLLDF_QMAX_T": [4.88, 3.5, 3.88, 2.5],
	        "EXT_MCBLLDF_QMAX_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCBLLDF_QMAX_TTT": [0.0, 0.0, 0.0, 0.0]
	)json", \
		1e-10, 1e-10)

CADET_BINDINGTEST("STERIC_MASS_ACTION", "EXT_STERIC_MASS_ACTION", (1,1,1), (1,1,0,1), (1.2, 2.0, 1.5, 80.0, 3.5, 2.7), (1.2, 2.0, 3.0, 1.5, 80.0, 3.5, 2.7), \
	R"json( "SMA_KA": [0.0, 3.55, 1.59],
	        "SMA_KD": [0.0, 10.0, 10.0],
	        "SMA_NU": [1.5, 2.0, 1.5],
	        "SMA_SIGMA": [0.0, 11.83, 10.6],
	        "SMA_LAMBDA": 100.0,
	        "SMA_REFC0": 2.0,
	        "SMA_REFQ": 1.1
	)json", \
	R"json( "SMA_KA": [0.0, 3.55, 7.7, 1.59],
	        "SMA_KD": [0.0, 10.0, 10.0, 10.0],
	        "SMA_NU": [1.5, 2.0, 3.7, 1.5],
	        "SMA_SIGMA": [0.0, 11.83, 10.0, 10.6],
	        "SMA_LAMBDA": 100.0,
	        "SMA_REFC0": 2.0,
	        "SMA_REFQ": 1.1
	)json", \
	R"json( "EXT_SMA_KA": [0.0, 0.0, 0.0],
	        "EXT_SMA_KA_T": [0.0, 3.55, 1.59],
	        "EXT_SMA_KA_TT": [0.0, 0.0, 0.0],
	        "EXT_SMA_KA_TTT": [0.0, 0.0, 0.0],
	        "EXT_SMA_KD": [0.0, 0.0, 0.0],
	        "EXT_SMA_KD_T": [0.0, 10.0, 10.0],
	        "EXT_SMA_KD_TT": [0.0, 0.0, 0.0],
	        "EXT_SMA_KD_TTT": [0.0, 0.0, 0.0],
	        "EXT_SMA_NU": [1.5, 0.0, 0.0],
	        "EXT_SMA_NU_T": [0.0, 2.0, 1.5],
	        "EXT_SMA_NU_TT": [0.0, 0.0, 0.0],
	        "EXT_SMA_NU_TTT": [0.0, 0.0, 0.0],
	        "EXT_SMA_SIGMA": [0.0, 0.0, 0.0],
	        "EXT_SMA_SIGMA_T": [0.0, 11.83, 10.6],
	        "EXT_SMA_SIGMA_TT": [0.0, 0.0, 0.0],
	        "EXT_SMA_SIGMA_TTT": [0.0, 0.0, 0.0],
	        "EXT_SMA_LAMBDA": 0.0,
	        "EXT_SMA_LAMBDA_T": 100.0,
	        "EXT_SMA_LAMBDA_TT": 0.0,
	        "EXT_SMA_LAMBDA_TTT": 0.0,
	        "EXT_SMA_REFC0": 2.0,
	        "EXT_SMA_REFQ": 1.1
	)json", \
	R"json( "EXT_SMA_KA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SMA_KA_T": [0.0, 3.55, 7.7, 1.59],
	        "EXT_SMA_KA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SMA_KA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SMA_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SMA_KD_T": [0.0, 10.0, 10.0, 10.0],
	        "EXT_SMA_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SMA_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SMA_NU": [1.5, 0.0, 0.0, 0.0],
	        "EXT_SMA_NU_T": [0.0, 2.0, 3.7, 1.5],
	        "EXT_SMA_NU_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SMA_NU_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SMA_SIGMA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SMA_SIGMA_T": [0.0, 11.83, 10.0, 10.6],
	        "EXT_SMA_SIGMA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SMA_SIGMA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SMA_LAMBDA": 0.0,
	        "EXT_SMA_LAMBDA_T": 100.0,
	        "EXT_SMA_LAMBDA_TT": 0.0,
	        "EXT_SMA_LAMBDA_TTT": 0.0,
	        "EXT_SMA_REFC0": 2.0,
	        "EXT_SMA_REFQ": 1.1
	)json", \
	1e-10, 1e-8, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)


CADET_BINDINGTEST_ALLBINDING("BI_STERIC_MASS_ACTION", "EXT_BI_STERIC_MASS_ACTION", (2,2,2), (1.2, 2.0, 1.5, 80.0, 80.0, 3.5, 3.5, 2.7, 2.7), \
	R"json( "BISMA_KA": [0.0, 3.55, 1.59, 0.0, 3.55, 1.59],
	        "BISMA_KD": [0.0, 10.0, 10.0, 0.0, 10.0, 10.0],
	        "BISMA_NU": [1.2, 2.0, 1.5, 1.5, 2.0, 1.5],
	        "BISMA_SIGMA": [0.0, 11.83, 10.6, 0.0, 11.83, 10.6],
	        "BISMA_LAMBDA": [100.0, 100.0]
	)json", \
	R"json( "EXT_BISMA_KA": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_BISMA_KA_T": [0.0, 3.55, 1.59, 0.0, 3.55, 1.59],
	        "EXT_BISMA_KA_TT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_BISMA_KA_TTT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_BISMA_KD": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_BISMA_KD_T": [0.0, 10.0, 10.0, 0.0, 10.0, 10.0],
	        "EXT_BISMA_KD_TT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_BISMA_KD_TTT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_BISMA_NU": [1.2, 0.0, 0.0, 1.5, 0.0, 0.0],
	        "EXT_BISMA_NU_T": [0.0, 2.0, 1.5, 0.0, 2.0, 1.5],
	        "EXT_BISMA_NU_TT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_BISMA_NU_TTT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_BISMA_SIGMA": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_BISMA_SIGMA_T": [0.0, 11.83, 10.6, 0.0, 11.83, 10.6],
	        "EXT_BISMA_SIGMA_TT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_BISMA_SIGMA_TTT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_BISMA_LAMBDA": [0.0, 0.0],
	        "EXT_BISMA_LAMBDA_T": [100.0, 100.0],
	        "EXT_BISMA_LAMBDA_TT": [0.0, 0.0],
	        "EXT_BISMA_LAMBDA_TTT": [0.0, 0.0]
	)json", \
	1e-10, 1e-8)


CADET_BINDINGTEST("SELF_ASSOCIATION", "EXT_SELF_ASSOCIATION", (1,1,1), (1,1,0,1), (1.2, 2.0, 1.5, 80.0, 3.5, 2.7), (1.2, 2.0, 3.0, 1.5, 80.0, 3.5, 2.7), \
	R"json( "SAI_KA1": [0.0, 3.55, 1.59],
	        "SAI_KA2": [0.0, 1.5, 2.5],
	        "SAI_KD": [0.0, 10.0, 10.0],
	        "SAI_NU": [1.5, 2.0, 1.5],
	        "SAI_SIGMA": [0.0, 11.83, 10.6],
	        "SAI_LAMBDA": 100.0
	)json", \
	R"json( "SAI_KA1": [0.0, 3.55, 7.7, 1.59],
	        "SAI_KA2": [0.0, 1.5, 2.0, 2.5],
	        "SAI_KD": [0.0, 10.0, 10.0, 10.0],
	        "SAI_NU": [1.5, 2.0, 3.7, 1.5],
	        "SAI_SIGMA": [0.0, 11.83, 10.0, 10.6],
	        "SAI_LAMBDA": 100.0
	)json", \
	R"json( "EXT_SAI_KA1": [0.0, 0.0, 0.0],
	        "EXT_SAI_KA1_T": [0.0, 3.55, 1.59],
	        "EXT_SAI_KA1_TT": [0.0, 0.0, 0.0],
	        "EXT_SAI_KA1_TTT": [0.0, 0.0, 0.0],
	        "EXT_SAI_KA2": [0.0, 0.0, 0.0],
	        "EXT_SAI_KA2_T": [0.0, 1.5, 2.5],
	        "EXT_SAI_KA2_TT": [0.0, 0.0, 0.0],
	        "EXT_SAI_KA2_TTT": [0.0, 0.0, 0.0],
	        "EXT_SAI_KD": [0.0, 0.0, 0.0],
	        "EXT_SAI_KD_T": [0.0, 10.0, 10.0],
	        "EXT_SAI_KD_TT": [0.0, 0.0, 0.0],
	        "EXT_SAI_KD_TTT": [0.0, 0.0, 0.0],
	        "EXT_SAI_NU": [1.5, 0.0, 0.0],
	        "EXT_SAI_NU_T": [0.0, 2.0, 1.5],
	        "EXT_SAI_NU_TT": [0.0, 0.0, 0.0],
	        "EXT_SAI_NU_TTT": [0.0, 0.0, 0.0],
	        "EXT_SAI_SIGMA": [0.0, 0.0, 0.0],
	        "EXT_SAI_SIGMA_T": [0.0, 11.83, 10.6],
	        "EXT_SAI_SIGMA_TT": [0.0, 0.0, 0.0],
	        "EXT_SAI_SIGMA_TTT": [0.0, 0.0, 0.0],
	        "EXT_SAI_LAMBDA": 0.0,
	        "EXT_SAI_LAMBDA_T": 100.0,
	        "EXT_SAI_LAMBDA_TT": 0.0,
	        "EXT_SAI_LAMBDA_TTT": 0.0
	)json", \
	R"json( "EXT_SAI_KA1": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SAI_KA1_T": [0.0, 3.55, 7.7, 1.59],
	        "EXT_SAI_KA1_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SAI_KA1_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SAI_KA2": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SAI_KA2_T": [0.0, 1.5, 2.0, 2.5],
	        "EXT_SAI_KA2_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SAI_KA2_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SAI_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SAI_KD_T": [0.0, 10.0, 10.0, 10.0],
	        "EXT_SAI_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SAI_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SAI_NU": [1.5, 0.0, 0.0, 0.0],
	        "EXT_SAI_NU_T": [0.0, 2.0, 3.7, 1.5],
	        "EXT_SAI_NU_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SAI_NU_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SAI_SIGMA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SAI_SIGMA_T": [0.0, 11.83, 10.0, 10.6],
	        "EXT_SAI_SIGMA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SAI_SIGMA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SAI_LAMBDA": 0.0,
	        "EXT_SAI_LAMBDA_T": 100.0,
	        "EXT_SAI_LAMBDA_TT": 0.0,
	        "EXT_SAI_LAMBDA_TTT": 0.0
	)json", \
	1e-10, 1e-4, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)


CADET_BINDINGTEST("SASKA", "EXT_SASKA", (1,1), (1,0,1), (1.0, 2.0, 0.0, 0.0), (1.0, 3.0, 2.0, 0.0, 0.0), \
	R"json( "SASKA_H": [1.5, 2.0],
	        "SASKA_K": [0.1, 0.3, 0.4, 0.5]
	)json", \
	R"json( "SASKA_H": [1.5, 3.0, 2.0],
	        "SASKA_K": [0.1, 0.0, 0.3, 0.0, 0.0, 0.0, 0.4, 0.0, 0.5]
	)json", \
	R"json( "EXT_SASKA_H": [0.0, 0.0],
	        "EXT_SASKA_H_T": [1.5, 2.0],
	        "EXT_SASKA_H_TT": [0.0, 0.0],
	        "EXT_SASKA_H_TTT": [0.0, 0.0],
	        "EXT_SASKA_K": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SASKA_K_T": [0.1, 0.3, 0.4, 0.5],
	        "EXT_SASKA_K_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SASKA_K_TTT": [0.0, 0.0, 0.0, 0.0]
	)json", \
	R"json( "EXT_SASKA_H": [0.0, 0.0, 0.0],
	        "EXT_SASKA_H_T": [1.5, 3.0, 2.0],
	        "EXT_SASKA_H_TT": [0.0, 0.0, 0.0],
	        "EXT_SASKA_H_TTT": [0.0, 0.0, 0.0],
	        "EXT_SASKA_K": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_SASKA_K_T": [0.1, 0.0, 0.3, 0.0, 0.0, 0.0, 0.4, 0.0, 0.5],
	        "EXT_SASKA_K_TT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_SASKA_K_TTT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_USED, CADET_COMPARE_BINDING_VS_NONBINDING)


CADET_BINDINGTEST("MULTI_COMPONENT_LDF_FREUNDLICH", "EXT_MULTI_COMPONENT_LDF_FREUNDLICH", (1,1), (1,0,1), (1.0, 2.0, 0.0, 0.0), (1.0, 3.0, 2.0, 0.0, 0.0), \
	R"json( "MCLDFFRL_KLDF": [1.14, 2.0],
	        "MCLDFFRL_KF": [1.3, 0.9],
	        "MCLDFFRL_EXP": [0.8, 3.5],
	        "MCLDFFRL_A": [3.0, 2.2, 1.5, 0.5],
	        "MCLDFFRL_TAU": 0.1
	)json", \
	R"json( "MCLDFFRL_KLDF": [1.14, 1.0, 2.0],
	        "MCLDFFRL_KF": [1.3, 2.0, 0.9],
	        "MCLDFFRL_EXP": [0.8, 3.0, 3.5],
	        "MCLDFFRL_A": [2.2, 1.1, 0.4, 0.1, 0.94, 2.8, 0.5, 1.2, 2.4],
	        "MCLDFFRL_TAU": 0.1
	)json", \
	R"json( "EXT_MCLDFFRL_KLDF": [0.0, 0.0],
	        "EXT_MCLDFFRL_KLDF_T": [1.14, 2.0],
	        "EXT_MCLDFFRL_KLDF_TT": [0.0, 0.0],
	        "EXT_MCLDFFRL_KLDF_TTT": [0.0, 0.0],
	        "EXT_MCLDFFRL_KF": [0.0, 0.0],
	        "EXT_MCLDFFRL_KF_T": [1.3, 0.9],
	        "EXT_MCLDFFRL_KF_TT": [0.0, 0.0],
	        "EXT_MCLDFFRL_KF_TTT": [0.0, 0.0],
	        "EXT_MCLDFFRL_EXP": [0.0, 0.0],
	        "EXT_MCLDFFRL_EXP_T": [0.8, 3.5],
	        "EXT_MCLDFFRL_EXP_TT": [0.0, 0.0],
	        "EXT_MCLDFFRL_EXP_TTT": [0.0, 0.0],
	        "EXT_MCLDFFRL_A": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCLDFFRL_A_T": [3.0, 2.2, 1.5, 0.5],
	        "EXT_MCLDFFRL_A_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCLDFFRL_A_TTT": [0.0, 0.0, 0.0, 0.0],
	        "MCLDFFRL_TAU": 0.1
	)json", \
	R"json( "EXT_MCLDFFRL_KLDF": [0.0, 0.0, 0.0],
	        "EXT_MCLDFFRL_KLDF_T": [1.14, 1.0, 2.0],
	        "EXT_MCLDFFRL_KLDF_TT": [0.0, 0.0, 0.0],
	        "EXT_MCLDFFRL_KLDF_TTT": [0.0, 0.0, 0.0],
	        "EXT_MCLDFFRL_KF": [0.0, 0.0, 0.0],
	        "EXT_MCLDFFRL_KF_T": [1.3, 2.0, 0.9],
	        "EXT_MCLDFFRL_KF_TT": [0.0, 0.0, 0.0],
	        "EXT_MCLDFFRL_KF_TTT": [0.0, 0.0, 0.0],
	        "EXT_MCLDFFRL_EXP": [0.0, 0.0, 0.0],
	        "EXT_MCLDFFRL_EXP_T": [0.8, 3.0, 3.5],
	        "EXT_MCLDFFRL_EXP_TT": [0.0, 0.0, 0.0],
	        "EXT_MCLDFFRL_EXP_TTT": [0.0, 0.0, 0.0],
	        "EXT_MCLDFFRL_A": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_MCLDFFRL_A_T": [2.2, 1.1, 0.4, 0.1, 0.94, 2.8, 0.5, 1.2, 2.4],
	        "EXT_MCLDFFRL_A_TT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_MCLDFFRL_A_TTT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "MCLDFFRL_TAU": 0.1
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_USED, CADET_DONT_COMPARE_BINDING_VS_NONBINDING)

CADET_BINDINGTEST("MULTI_COMPONENT_SIPS", "EXT_MULTI_COMPONENT_SIPS", (1, 1, 1, 1), (1, 0, 1, 1, 1), (1.0, 0.0, 2.0, -1e-4, 0.0, 0.0, 0.0, 0.0), (1.0, 3.0, 0.0, 2.0, -1e-4, 0.0, 0.0, 0.0, 0.0), \
	R"json( "SIPS_KA": [1.14, 2.0, 1.14, 2.0],
	        "SIPS_KD": [0.004, 0.008, 0.004, 0.008],
	        "SIPS_QMAX": [4.88, 3.5, 4.88, 3.5],
	        "SIPS_EXP": [1.2, 1.6, 1.2, 1.6],
	        "SIPS_REFC0": 2.0,
	        "SIPS_REFQ": 1.1,
	        "SIPS_LINEAR_THRESHOLD": 1e-10
	)json", \
	R"json( "SIPS_KA": [1.14, 1.0, 2.0, 1.14, 2.0],
	        "SIPS_KD": [0.004, 2.0, 0.008, 0.004, 0.008],
	        "SIPS_QMAX": [4.88, 3.0, 3.5, 4.88, 3.5],
	        "SIPS_EXP": [1.2, 1.5,  1.6, 1.2, 1.6],
	        "SIPS_REFC0": 2.0,
	        "SIPS_REFQ": 1.1,
	        "SIPS_LINEAR_THRESHOLD": 1e-10
	)json", \
	R"json( "EXT_SIPS_KA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_KA_T": [1.14, 2.0, 1.14, 2.0],
	        "EXT_SIPS_KA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_KA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_KD_T": [0.004, 0.008, 0.004, 0.008],
	        "EXT_SIPS_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_QMAX": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_QMAX_T": [4.88, 3.5, 4.88, 3.5],
	        "EXT_SIPS_QMAX_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_QMAX_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_EXP": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_EXP_T": [1.2, 1.6, 1.2, 1.6],
	        "EXT_SIPS_EXP_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_EXP_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_REFC0": 2.0,
	        "EXT_SIPS_REFQ": 1.1,
	        "SIPS_LINEAR_THRESHOLD": 1e-10
	)json", \
	R"json( "EXT_SIPS_KA": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_KA_T": [1.14, 1.0, 2.0, 1.14, 2.0],
	        "EXT_SIPS_KA_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_KA_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_KD": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_KD_T": [0.004, 2.0, 0.008, 0.004, 0.008],
	        "EXT_SIPS_KD_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_KD_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_QMAX": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_QMAX_T": [4.88, 3.0, 3.5, 4.88, 3.5],
	        "EXT_SIPS_QMAX_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_QMAX_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_EXP": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_EXP_T": [1.2, 1.5, 1.6, 1.2, 1.6],
	        "EXT_SIPS_EXP_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_EXP_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_SIPS_REFC0": 2.0,
	        "EXT_SIPS_REFQ": 1.1,
	        "SIPS_LINEAR_THRESHOLD": 1e-10
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)


// Note: every binding component has two bound states, which are stored component-major, that is,
//       q_{0,A}, q_{0,B}, q_{1,A}, q_{1,B}. The parameters, in contrast, are state-major.
CADET_BINDINGTEST("MULTI_COMPONENT_SPREADING", "EXT_MULTI_COMPONENT_SPREADING", (2,2), (2,0,2), (1.0, 2.0, 0.1, 0.2, 0.3, 0.4), (1.0, 3.0, 2.0, 0.1, 0.2, 0.3, 0.4), \
	R"json( "MCSPR_KA": [1.14, 2.0, 0.5, 0.3],
	        "MCSPR_KD": [0.004, 0.008, 0.02, 0.05],
	        "MCSPR_QMAX": [4.88, 3.5, 2.5, 1.5],
	        "MCSPR_K12": [0.3, 0.1],
	        "MCSPR_K21": [0.05, 0.2]
	)json", \
	R"json( "MCSPR_KA": [1.14, 1.0, 2.0, 0.5, 2.0, 0.3],
	        "MCSPR_KD": [0.004, 2.0, 0.008, 0.02, 1.0, 0.05],
	        "MCSPR_QMAX": [4.88, 3.0, 3.5, 2.5, 2.0, 1.5],
	        "MCSPR_K12": [0.3, 0.7, 0.1],
	        "MCSPR_K21": [0.05, 0.9, 0.2]
	)json", \
	R"json( "EXT_MCSPR_KA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCSPR_KA_T": [1.14, 2.0, 0.5, 0.3],
	        "EXT_MCSPR_KA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCSPR_KA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCSPR_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCSPR_KD_T": [0.004, 0.008, 0.02, 0.05],
	        "EXT_MCSPR_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCSPR_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCSPR_QMAX": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCSPR_QMAX_T": [4.88, 3.5, 2.5, 1.5],
	        "EXT_MCSPR_QMAX_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCSPR_QMAX_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MCSPR_K12": [0.0, 0.0],
	        "EXT_MCSPR_K12_T": [0.3, 0.1],
	        "EXT_MCSPR_K12_TT": [0.0, 0.0],
	        "EXT_MCSPR_K12_TTT": [0.0, 0.0],
	        "EXT_MCSPR_K21": [0.0, 0.0],
	        "EXT_MCSPR_K21_T": [0.05, 0.2],
	        "EXT_MCSPR_K21_TT": [0.0, 0.0],
	        "EXT_MCSPR_K21_TTT": [0.0, 0.0]
	)json", \
	R"json( "EXT_MCSPR_KA": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_MCSPR_KA_T": [1.14, 1.0, 2.0, 0.5, 2.0, 0.3],
	        "EXT_MCSPR_KA_TT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_MCSPR_KA_TTT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_MCSPR_KD": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_MCSPR_KD_T": [0.004, 2.0, 0.008, 0.02, 1.0, 0.05],
	        "EXT_MCSPR_KD_TT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_MCSPR_KD_TTT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_MCSPR_QMAX": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_MCSPR_QMAX_T": [4.88, 3.0, 3.5, 2.5, 2.0, 1.5],
	        "EXT_MCSPR_QMAX_TT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_MCSPR_QMAX_TTT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_MCSPR_K12": [0.0, 0.0, 0.0],
	        "EXT_MCSPR_K12_T": [0.3, 0.7, 0.1],
	        "EXT_MCSPR_K12_TT": [0.0, 0.0, 0.0],
	        "EXT_MCSPR_K12_TTT": [0.0, 0.0, 0.0],
	        "EXT_MCSPR_K21": [0.0, 0.0, 0.0],
	        "EXT_MCSPR_K21_T": [0.05, 0.9, 0.2],
	        "EXT_MCSPR_K21_TT": [0.0, 0.0, 0.0],
	        "EXT_MCSPR_K21_TTT": [0.0, 0.0, 0.0]
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)


// @todo Find a better starting point for consistent initialization
CADET_BINDINGTEST("MULTISTATE_STERIC_MASS_ACTION", "EXT_MULTISTATE_STERIC_MASS_ACTION", (1,2,1), (1,2,0,1), (1.2, 2.0, 1.5, 80.0, 2.5, 2.7, 1.8), (1.2, 2.0, 3.0, 1.5, 80.0, 2.5, 2.7, 1.8), \
	R"json( "MSSMA_KA": [0.0, 3.55, 1.59, 4.0],
	        "MSSMA_KD": [0.0, 10.0, 10.0, 10.0],
	        "MSSMA_NU": [1.2, 1.5, 2.0, 1.9],
	        "MSSMA_SIGMA": [0.0, 11.83, 10.6, 9.8],
	        "MSSMA_RATES": [0.0, 0.9, 0.8, 1.2, 1.1, 1.4],
	        "MSSMA_LAMBDA": 100.0
	)json", \
	R"json( "MSSMA_KA": [0.0, 3.55, 1.59, 4.0],
	        "MSSMA_KD": [0.0, 10.0, 10.0, 10.0],
	        "MSSMA_NU": [1.2, 1.5, 2.0, 1.9],
	        "MSSMA_SIGMA": [0.0, 11.83, 10.6, 9.8],
	        "MSSMA_RATES": [0.0, 0.9, 0.8, 1.2, 1.1, 1.4],
	        "MSSMA_LAMBDA": 100.0
	)json", \
	R"json( "EXT_MSSMA_KA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_KA_T": [0.0, 3.55, 1.59, 4.0],
	        "EXT_MSSMA_KA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_KA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_KD_T": [0.0, 10.0, 10.0, 10.0, 0.0],
	        "EXT_MSSMA_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_NU": [1.2, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_NU_T": [0.0, 1.5, 2.0, 1.9],
	        "EXT_MSSMA_NU_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_NU_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_SIGMA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_SIGMA_T": [0.0, 11.83, 10.6, 9.8],
	        "EXT_MSSMA_SIGMA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_SIGMA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_RATES": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_RATES_T": [0.0, 0.9, 0.8, 1.2, 1.1, 1.4],
	        "EXT_MSSMA_RATES_TT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_RATES_TTT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_LAMBDA": 0.0,
	        "EXT_MSSMA_LAMBDA_T": 100.0,
	        "EXT_MSSMA_LAMBDA_TT": 0.0,
	        "EXT_MSSMA_LAMBDA_TTT": 0.0
	)json", \
	R"json( "EXT_MSSMA_KA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_KA_T": [0.0, 3.55, 1.59, 4.0],
	        "EXT_MSSMA_KA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_KA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_KD_T": [0.0, 10.0, 10.0, 10.0, 0.0],
	        "EXT_MSSMA_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_NU": [1.2, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_NU_T": [0.0, 1.5, 2.0, 1.9],
	        "EXT_MSSMA_NU_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_NU_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_SIGMA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_SIGMA_T": [0.0, 11.83, 10.6, 9.8],
	        "EXT_MSSMA_SIGMA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_SIGMA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_RATES": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_RATES_T": [0.0, 0.9, 0.8, 1.2, 1.1, 1.4],
	        "EXT_MSSMA_RATES_TT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_RATES_TTT": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_MSSMA_LAMBDA": 0.0,
	        "EXT_MSSMA_LAMBDA_T": 100.0,
	        "EXT_MSSMA_LAMBDA_TT": 0.0,
	        "EXT_MSSMA_LAMBDA_TTT": 0.0
	)json", \
	1e-10, 5e-2, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)


CADET_BINDINGTEST_SINGLE("SIMPLIFIED_MULTISTATE_STERIC_MASS_ACTION", (1,2,1), (1,2,0,1), (1.2, 2.0, 1.5, 80.0, 2.5, 2.7, 1.8), (1.2, 2.0, 3.0, 1.5, 80.0, 2.5, 2.7, 1.8), \
	R"json( "SMSSMA_KA": [0.0, 3.55, 1.59, 4.0],
	        "SMSSMA_KD": [0.0, 10.0, 10.0, 10.0],
	        "SMSSMA_NU_MIN": [0.0, 1.5, 1.9],
	        "SMSSMA_NU_MAX": [0.0, 2.0, 2.1],
	        "SMSSMA_NU_QUAD": [0.0, 0.1, 0.1],
	        "SMSSMA_SIGMA_MIN": [0.0, 10.6, 9.8],
	        "SMSSMA_SIGMA_MAX": [0.0, 11.83, 10.1],
	        "SMSSMA_SIGMA_QUAD": [0.0, -0.1, -0.8],
	        "SMSSMA_KSW": [0.0, 0.9, 1.4],
	        "SMSSMA_KSW_LIN": [0.0, 0.1, 0.1],
	        "SMSSMA_KSW_QUAD": [0.0, -0.2, -0.1],
	        "SMSSMA_KWS": [0.0, 0.8, 1.1],
	        "SMSSMA_KWS_LIN": [0.0, 0.2, 0.3],
	        "SMSSMA_KWS_QUAD": [0.0, -0.1, -0.1],
	        "SMSSMA_LAMBDA": 100.0,
	        "SMSSMA_NU_SALT": 1.2
	)json", \
	R"json( "SMSSMA_KA": [0.0, 3.55, 1.59, 4.0],
	        "SMSSMA_KD": [0.0, 10.0, 10.0, 10.0],
	        "SMSSMA_NU_MIN": [0.0, 1.5, 0.0, 1.9],
	        "SMSSMA_NU_MAX": [0.0, 2.0, 0.0, 2.1],
	        "SMSSMA_NU_QUAD": [0.0, 0.1, 0.0, 0.1],
	        "SMSSMA_SIGMA_MIN": [0.0, 10.6, 0.0, 9.8],
	        "SMSSMA_SIGMA_MAX": [0.0, 11.83, 0.0, 10.1],
	        "SMSSMA_SIGMA_QUAD": [0.0, -0.1, 0.0, -0.8],
	        "SMSSMA_KSW": [0.0, 0.9, 0.0, 1.4],
	        "SMSSMA_KSW_LIN": [0.0, 0.1, 0.0, 0.1],
	        "SMSSMA_KSW_QUAD": [0.0, -0.2, 0.0, -0.1],
	        "SMSSMA_KWS": [0.0, 0.8, 0.0, 1.1],
	        "SMSSMA_KWS_LIN": [0.0, 0.2, 0.0, 0.3],
	        "SMSSMA_KWS_QUAD": [0.0, -0.1, 0.0, -0.1],
	        "SMSSMA_LAMBDA": 100.0,
	        "SMSSMA_NU_SALT": 1.2
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)

CADET_BINDINGTEST("GENERALIZED_ION_EXCHANGE", "EXT_GENERALIZED_ION_EXCHANGE", (1,0,1,1), (1,0,1,0,1), (1.2, 0.5, 2.0, 1.5, 80.0, 3.5, 2.7), (1.2, 0.5, 2.0, 3.0, 1.5, 80.0, 3.5, 2.7), \
	R"json( "GIEX_KA": [0.0, 0.0, 3.55, 1.59],
	        "GIEX_KA_LIN": [0.0, 0.0, 0.8, 0.9],
	        "GIEX_KA_QUAD": [0.0, 0.0, 0.5, 0.6],
	        "GIEX_KA_SALT": [0.0, 0.0, 1.2, 0.8],
	        "GIEX_KA_PROT": [0.0, 0.0, 1.1, 0.9],
	        "GIEX_KD": [0.0, 0.0, 10.0, 10.0],
	        "GIEX_KD_LIN": [0.0, 0.0, 0.6, 0.5],
	        "GIEX_KD_QUAD": [0.0, 0.0, 0.9, 0.7],
	        "GIEX_KD_SALT": [0.0, 0.0, 1.0, 1.2],
	        "GIEX_KD_PROT": [0.0, 0.0, 0.9, 1.1],
	        "GIEX_NU": [1.2, 0.0, 2.0, 1.5],
	        "GIEX_NU_LIN": [0.0, 0.0, 0.5, 1.1],
	        "GIEX_NU_QUAD": [0.0, 0.0, 0.8, 0.9],
	        "GIEX_SIGMA": [0.0, 0.0, 11.83, 10.6],
	        "GIEX_LAMBDA": 100.0,
	        "GIEX_REFC0": 2.0,
	        "GIEX_REFQ": 50.0,
	        "GIEX_PHREFC0": 2.5,
	        "GIEX_PHREFQ": 45.0
	)json", \
	R"json( "GIEX_KA": [0.0, 0.0, 3.55, 7.7, 1.59],
	        "GIEX_KA_LIN": [0.0, 0.0, 0.8, 1.2, 0.9],
	        "GIEX_KA_QUAD": [0.0, 0.0, 0.5, 3.2, 0.6],
	        "GIEX_KA_SALT": [0.0, 0.0, 1.2, 4.1, 0.8],
	        "GIEX_KA_PROT": [0.0, 0.0, 1.1, 6.1, 0.9],
	        "GIEX_KD": [0.0, 0.0, 10.0, 10.0, 10.0],
	        "GIEX_KD_LIN": [0.0, 0.0, 0.6, 0.9, 0.5],
	        "GIEX_KD_QUAD": [0.0, 0.0, 0.9, 2.1, 0.7],
	        "GIEX_KD_SALT": [0.0, 0.0, 1.0, 3.7, 1.2],
	        "GIEX_KD_PROT": [0.0, 0.0, 0.9, 4.8, 1.1],
	        "GIEX_NU": [1.2, 0.0, 2.0, 3.7, 1.5],
	        "GIEX_NU_LIN": [0.0, 0.0, 0.5, 1.3, 1.1],
	        "GIEX_NU_QUAD": [0.0, 0.0, 0.8, 4.7, 0.9],
	        "GIEX_SIGMA": [0.0, 0.0, 11.83, 10.0, 10.6],
	        "GIEX_LAMBDA": 100.0,
	        "GIEX_REFC0": 2.0,
	        "GIEX_REFQ": 50.0,
	        "GIEX_PHREFC0": 2.5,
	        "GIEX_PHREFQ": 45.0
	)json", \
	R"json( "EXT_GIEX_KA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_T": [0.0, 0.0, 3.55, 1.59],
	        "EXT_GIEX_KA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_LIN": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_LIN_T": [0.0, 0.0, 0.8, 0.9],
	        "EXT_GIEX_KA_LIN_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_LIN_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_QUAD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_QUAD_T": [0.0, 0.0, 0.5, 0.6],
	        "EXT_GIEX_KA_QUAD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_QUAD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_SALT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_SALT_T": [0.0, 0.0, 1.2, 0.8],
	        "EXT_GIEX_KA_SALT_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_SALT_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_PROT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_PROT_T": [0.0, 0.0, 1.1, 0.9],
	        "EXT_GIEX_KA_PROT_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_PROT_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_T": [0.0, 0.0, 10.0, 10.0],
	        "EXT_GIEX_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_LIN": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_LIN_T": [0.0, 0.0, 0.6, 0.5],
	        "EXT_GIEX_KD_LIN_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_LIN_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_QUAD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_QUAD_T": [0.0, 0.0, 0.9, 0.7],
	        "EXT_GIEX_KD_QUAD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_QUAD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_SALT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_SALT_T": [0.0, 0.0, 1.0, 1.2],
	        "EXT_GIEX_KD_SALT_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_SALT_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_PROT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_PROT_T": [0.0, 0.0, 0.9, 1.1],
	        "EXT_GIEX_KD_PROT_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_PROT_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_NU": [1.2, 0.0, 0.0, 0.0],
	        "EXT_GIEX_NU_T": [0.0, 0.0, 2.0, 1.5],
	        "EXT_GIEX_NU_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_NU_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_NU_LIN": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_NU_LIN_T": [0.0, 0.0, 0.5, 1.1],
	        "EXT_GIEX_NU_LIN_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_NU_LIN_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_NU_QUAD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_NU_QUAD_T": [0.0, 0.0, 0.8, 0.9],
	        "EXT_GIEX_NU_QUAD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_NU_QUAD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_SIGMA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_SIGMA_T": [0.0, 0.0, 11.83, 10.6],
	        "EXT_GIEX_SIGMA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_SIGMA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_LAMBDA": 0.0,
	        "EXT_GIEX_LAMBDA_T": 100.0,
	        "EXT_GIEX_LAMBDA_TT": 0.0,
	        "EXT_GIEX_LAMBDA_TTT": 0.0,
	        "EXT_GIEX_REFC0": 2.0,
	        "EXT_GIEX_REFQ": 50.0,
	        "EXT_GIEX_PHREFC0": 2.5,
	        "EXT_GIEX_PHREFQ": 45.0
	)json", \
	R"json( "EXT_GIEX_KA": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_T": [0.0, 0.0, 3.55, 7.7, 1.59],
	        "EXT_GIEX_KA_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_LIN": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_LIN_T": [0.0, 0.0, 0.8, 5.5, 0.9],
	        "EXT_GIEX_KA_LIN_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_LIN_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_QUAD": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_QUAD_T": [0.0, 0.0, 0.5, 4.2, 0.6],
	        "EXT_GIEX_KA_QUAD_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_QUAD_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_SALT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_SALT_T": [0.0, 0.0, 1.2, 6.3, 0.8],
	        "EXT_GIEX_KA_SALT_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_SALT_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_PROT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_PROT_T": [0.0, 0.0, 1.1, 3.6, 0.9],
	        "EXT_GIEX_KA_PROT_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KA_PROT_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_T": [0.0, 0.0, 10.0, 10.0, 10.0],
	        "EXT_GIEX_KD_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_LIN": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_LIN_T": [0.0, 0.0, 0.6, 2.4, 0.5],
	        "EXT_GIEX_KD_LIN_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_LIN_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_QUAD": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_QUAD_T": [0.0, 0.0, 0.9, 2.1, 0.7],
	        "EXT_GIEX_KD_QUAD_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_QUAD_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_SALT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_SALT_T": [0.0, 0.0, 1.0, 3.4, 1.2],
	        "EXT_GIEX_KD_SALT_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_SALT_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_PROT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_PROT_T": [0.0, 0.0, 0.9, 8.0, 1.1],
	        "EXT_GIEX_KD_PROT_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_KD_PROT_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_NU": [1.2, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_NU_T": [0.0, 0.0, 2.0, 3.7, 1.5],
	        "EXT_GIEX_NU_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_NU_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_NU_LIN": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_NU_LIN_T": [0.0, 0.0, 0.5, 3.0, 1.1],
	        "EXT_GIEX_NU_LIN_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_NU_LIN_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_NU_QUAD": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_NU_QUAD_T": [0.0, 0.0, 0.8, 2.2, 0.9],
	        "EXT_GIEX_NU_QUAD_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_NU_QUAD_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_SIGMA": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_SIGMA_T": [0.0, 0.0, 11.83, 10.0, 10.6],
	        "EXT_GIEX_SIGMA_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_SIGMA_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_GIEX_LAMBDA": 0.0,
	        "EXT_GIEX_LAMBDA_T": 100.0,
	        "EXT_GIEX_LAMBDA_TT": 0.0,
	        "EXT_GIEX_LAMBDA_TTT": 0.0,
	        "EXT_GIEX_REFC0": 2.0,
	        "EXT_GIEX_REFQ": 50.0,
	        "EXT_GIEX_PHREFC0": 2.5,
	        "EXT_GIEX_PHREFQ": 45.0
	)json", \
	1e-10, 1e-8, CADET_NONBINDING_LIQUIDPHASE_COMP_USED, CADET_COMPARE_BINDING_VS_NONBINDING)

	TEST_CASE("MULTI_COMPONENT_COLLOIDAL binding model analytic Jacobian vs AD with PH single protein", "[Jacobian],[AD],[BindingModel],[MULTI_COMPONENT_COLLOIDAL]")
			{
				const unsigned int nBound[] = { 0, 0, 1 };
				const double state[] = { 0.9, 1.1, 1.5e-2, 3.2e-2 };
				char const* const config = R"json({
			"COL_PHI": 49232983.6522396,
			"COL_KAPPA_EXP": 1.8,
			"COL_KAPPA_FACT": 1e7,
			"COL_KAPPA_CONST": 1.2,
			"COL_CORDNUM": 4.0,
			"COL_LOGKEQ_PH_EXP": [0.0, 0.0, 1.3, 2.3, 1.8],
			"COL_LOGKEQ_SALT_POWEXP": [0.0, 0.0, 1.4, 1.5, 1.6],
			"COL_LOGKEQ_SALT_POWFACT": [0.0, 0.0, 1.7, 1.9, 2.0],
			"COL_LOGKEQ_SALT_EXPFACT": [0.0, 0.0, 2.1, 2.2, 2.4],
			"COL_LOGKEQ_SALT_EXPARGMULT": [0.0, 0.0, 2.5, 2.6, 0.6],
			"COL_BPP_PH_EXP": [0.0, 0.0, 2.5, 2.4, 2.3],
			"COL_BPP_SALT_POWEXP": [0.0, 0.0, 1.1, 1.2, 1.3],
			"COL_BPP_SALT_POWFACT": [0.0, 0.0, 2.9, 2.8, 2.7],
			"COL_BPP_SALT_EXPFACT": [0.0, 0.0, 1.3, 1.7, 2.1],
			"COL_BPP_SALT_EXPARGMULT": [0.0, 0.0, 3.0, 2.8, 2.6],
			"COL_PROTEIN_RADIUS": [0.0, 0.0, 1.1e-8, 2.0e-8, 3.0e-8],
			"COL_KKIN": [0.0, 0.0, 0.9, 1.4, 1.9],
			"COL_LINEAR_THRESHOLD": 1e-12,
			"COL_USE_PH": 1
		})json";
				for (int bindMode = 0; bindMode < 2; ++bindMode)
				{
					const bool isKinetic = bindMode;
					SECTION(std::string("Binding mode ") + (isKinetic ? "dynamic" : "quasi-stationary"))
					{
						cadet::test::binding::testJacobianAD("MULTI_COMPONENT_COLLOIDAL", sizeof(nBound) / sizeof(unsigned int), nBound, isKinetic, config, state);
					}
				}
			}	


	TEST_CASE("MULTI_COMPONENT_COLLOIDAL binding model analytic Jacobian vs AD with PH multi protein", "[Jacobian],[AD],[BindingModel],[MULTI_COMPONENT_COLLOIDAL]")
	{
		const unsigned int nBound[] = { 0, 0, 1, 1, 1};
		const double state[] = { 0.9, 1.1, 1.5e-2, 3.2e-3, 1.5e-5, 3.2e-5, 1.5e-5, 3.2e-5 };
		double FDsignAbsTol = 1e-10; // specific tolerance for this test, non-default value
		char const* const config = R"json({
			"COL_PHI": 49232983.6522396,
			"COL_KAPPA_EXP": 1.8,
			"COL_KAPPA_FACT": 1e7,
			"COL_KAPPA_CONST": 1.2,
			"COL_CORDNUM": 4.0,
			"COL_LOGKEQ_PH_EXP": [0.0, 0.0, 1.3, 2.3, 1.8],
			"COL_LOGKEQ_SALT_POWEXP": [0.0, 0.0, 1.4, 1.5, 1.6],
			"COL_LOGKEQ_SALT_POWFACT": [0.0, 0.0, 1.7, 1.9, 2.0],
			"COL_LOGKEQ_SALT_EXPFACT": [0.0, 0.0, 2.1, 2.2, 2.4],
			"COL_LOGKEQ_SALT_EXPARGMULT": [0.0, 0.0, 2.5, 2.6, 0.6],
			"COL_BPP_PH_EXP": [0.0, 0.0, 2.5, 2.4, 2.3],
			"COL_BPP_SALT_POWEXP": [0.0, 0.0, 1.1, 1.2, 1.3],
			"COL_BPP_SALT_POWFACT": [0.0, 0.0, 2.9, 2.8, 2.7],
			"COL_BPP_SALT_EXPFACT": [0.0, 0.0, 1.3, 1.7, 2.1],
			"COL_BPP_SALT_EXPARGMULT": [0.0, 0.0, 3.0, 2.8, 2.6],
			"COL_PROTEIN_RADIUS": [0.0, 0.0, 1.1e-8, 2.0e-8, 3.0e-8],
			"COL_KKIN": [0.0, 0.0, 0.9, 1.4, 1.9],
			"COL_LINEAR_THRESHOLD": 1e-12,
			"COL_USE_PH": 1
		})json";
		for (int bindMode = 0; bindMode < 2; ++bindMode)
		{
			const bool isKinetic = bindMode;
			SECTION(std::string("Binding mode ") + (isKinetic ? "dynamic" : "quasi-stationary"))
			{
				cadet::test::binding::testJacobianAD("MULTI_COMPONENT_COLLOIDAL", sizeof(nBound) / sizeof(unsigned int), nBound, isKinetic, config, state, FDsignAbsTol);
			}
		}
	}

TEST_CASE("MULTI_COMPONENT_COLLOIDAL binding model analytic Jacobian vs AD without PH", "[Jacobian],[AD],[BindingModel],[MULTI_COMPONENT_COLLOIDAL]")
{
	const unsigned int nBound[] = {0, 1, 1, 1};
	const double state[] = {0.9, 1.1e-1, 3.2e-3, 1e-2, 2e-3, 1e-4, 1e-3};
	char const* const config = R"json({
			"COL_PHI": 49232983.6522396,
			"COL_KAPPA_EXP": 1.8,
			"COL_KAPPA_FACT": 1e7,
			"COL_KAPPA_CONST": 1.2,
			"COL_CORDNUM": 4.0,
			"COL_LOGKEQ_PH_EXP": [0.0, 1.3, 2.3, 1.8],
			"COL_LOGKEQ_SALT_POWEXP": [0.0, 1.4, 1.5, 1.6],
			"COL_LOGKEQ_SALT_POWFACT": [0.0, 1.7, 1.9, 2.0],
			"COL_LOGKEQ_SALT_EXPFACT": [0.0, 2.1, 2.2, 2.4],
			"COL_LOGKEQ_SALT_EXPARGMULT": [0.0, 2.5, 2.6, 0.6],
			"COL_BPP_PH_EXP": [0.0, 2.5, 2.4, 2.3],
			"COL_BPP_SALT_POWEXP": [0.0, 1.1, 1.2, 1.3],
			"COL_BPP_SALT_POWFACT": [0.0, 2.9, 2.8, 2.7],
			"COL_BPP_SALT_EXPFACT": [0.0, 1.3, 1.7, 2.1],
			"COL_BPP_SALT_EXPARGMULT": [0.0, 3.0, 2.8, 2.6],
			"COL_PROTEIN_RADIUS": [0.0, 1.1e-8, 2.0e-8, 3.0e-8],
			"COL_KKIN": [0.0, 0.9, 1.4, 1.9],
			"COL_LINEAR_THRESHOLD": 1e-12,
			"COL_USE_PH": 0
		})json";
	for (int bindMode = 0; bindMode < 2; ++bindMode)
	{
		const bool isKinetic = bindMode;
		SECTION(std::string("Binding mode ") + (isKinetic ? "dynamic" : "quasi-stationary"))
		{
			cadet::test::binding::testJacobianAD("MULTI_COMPONENT_COLLOIDAL", sizeof(nBound) / sizeof(unsigned int), nBound, isKinetic, config, state);
		}
	}
}

TEST_CASE("MULTI_COMPONENT_COLLOIDAL binding model analytic Jacobian vs AD with PH low conc", "[Jacobian],[AD],[BindingModel],[MULTI_COMPONENT_COLLOIDAL]")
{
	const unsigned int nBound[] = {0, 0, 1, 1, 1};
	const double state[] = {0.9, 1.1, 1.5, 2.3, 2.9, 1e-7, 2e-7, 5e-7};
	char const* const config = R"json({
			"COL_PHI": 0.56,
			"COL_KAPPA_EXP": 0.8,
			"COL_KAPPA_FACT": 1e7,
			"COL_KAPPA_CONST": 1.2,
			"COL_CORDNUM": 4.0,
			"COL_LOGKEQ_PH_EXP": [0.0, 0.0, 1.3, 2.3, 1.8],
			"COL_LOGKEQ_SALT_POWEXP": [0.0, 0.0, 1.4, 1.5, 1.6],
			"COL_LOGKEQ_SALT_POWFACT": [0.0, 0.0, 1.7, 1.9, 2.0],
			"COL_LOGKEQ_SALT_EXPFACT": [0.0, 0.0, 2.1, 2.2, 2.4],
			"COL_LOGKEQ_SALT_EXPARGMULT": [0.0, 0.0, 2.5, 2.6, 0.6],
			"COL_BPP_PH_EXP": [0.0, 0.0, 0.5, 0.4, 0.3],
			"COL_BPP_SALT_POWEXP": [0.0, 0.0, 1.1, 1.2, 1.3],
			"COL_BPP_SALT_POWFACT": [0.0, 0.0, 2.9, 2.8, 2.7],
			"COL_BPP_SALT_EXPFACT": [0.0, 0.0, 1.3, 1.7, 2.1],
			"COL_BPP_SALT_EXPARGMULT": [0.0, 0.0, 3.0, 2.8, 2.6],
			"COL_PROTEIN_RADIUS": [0.0, 0.0, 1.1e-8, 2.0e-8, 3.0e-8],
			"COL_KKIN": [0.0, 0.0, 0.9, 1.4, 1.9],
			"COL_LINEAR_THRESHOLD": 1e-5,
			"COL_USE_PH": 1
		})json";
	for (int bindMode = 0; bindMode < 2; ++bindMode)
	{
		const bool isKinetic = bindMode;
		SECTION(std::string("Binding mode ") + (isKinetic ? "dynamic" : "quasi-stationary"))
		{
			cadet::test::binding::testJacobianAD("MULTI_COMPONENT_COLLOIDAL", sizeof(nBound) / sizeof(unsigned int), nBound, isKinetic, config, state, true);
		}
	}
}

TEST_CASE("MULTI_COMPONENT_COLLOIDAL binding model analytic Jacobian vs AD without PH low conc", "[Jacobian],[AD],[BindingModel],[MULTI_COMPONENT_COLLOIDAL]")
{
	const unsigned int nBound[] = {0, 1, 1, 1};
	const double state[] = {0.9, 1.1, 2.3, 2.9, 1e-7, 2e-7, 5e-7};
	char const* const config = R"json({
			"COL_PHI": 0.56,
			"COL_KAPPA_EXP": 0.8,
			"COL_KAPPA_FACT": 1e7,
			"COL_KAPPA_CONST": 1.2,
			"COL_CORDNUM": 4.0,
			"COL_LOGKEQ_PH_EXP": [0.0, 1.3, 2.3, 1.8],
			"COL_LOGKEQ_SALT_POWEXP": [0.0, 1.4, 1.5, 1.6],
			"COL_LOGKEQ_SALT_POWFACT": [0.0, 1.7, 1.9, 2.0],
			"COL_LOGKEQ_SALT_EXPFACT": [0.0, 2.1, 2.2, 2.4],
			"COL_LOGKEQ_SALT_EXPARGMULT": [0.0, 2.5, 2.6, 0.6],
			"COL_BPP_PH_EXP": [0.0, 0.5, 0.4, 0.3],
			"COL_BPP_SALT_POWEXP": [0.0, 1.1, 1.2, 1.3],
			"COL_BPP_SALT_POWFACT": [0.0, 2.9, 2.8, 2.7],
			"COL_BPP_SALT_EXPFACT": [0.0, 1.3, 1.7, 2.1],
			"COL_BPP_SALT_EXPARGMULT": [0.0, 3.0, 2.8, 2.6],
			"COL_PROTEIN_RADIUS": [0.0, 1.1e-8, 2.0e-8, 3.0e-8],
			"COL_KKIN": [0.0, 0.9, 1.4, 1.9],
			"COL_LINEAR_THRESHOLD": 1e-5,
			"COL_USE_PH": 0
		})json";
	for (int bindMode = 0; bindMode < 2; ++bindMode)
	{
		const bool isKinetic = bindMode;
		SECTION(std::string("Binding mode ") + (isKinetic ? "dynamic" : "quasi-stationary"))
		{
			cadet::test::binding::testJacobianAD("MULTI_COMPONENT_COLLOIDAL", sizeof(nBound) / sizeof(unsigned int), nBound, isKinetic, config, state, true);
		}
	}
}

CADET_BINDINGTEST("HIC_WATER_ON_HYDROPHOBIC_SURFACES", "EXT_HIC_WATER_ON_HYDROPHOBIC_SURFACES", (0,1,1), (0,1,1,0), (1.0, 2.0, 3.0, 0.0, 0.0), (1.0, 2.0, 3.0, 4.0, 0.0, 0.0), \
	R"json( "HICWHS_KA": [0.0, 0.872767843365959, 1.74553568673192],
	        "HICWHS_KD": [0.0, 44.9707701873943, 89.9415403747886],
	        "HICWHS_BETA0": 0.0184390384521496,
	        "HICWHS_BETA1": 0.000797098469630127,
	        "HICWHS_NU": [0.0, 10, 20],
	        "HICWHS_QMAX": [0.0, 1000, 2000]
	)json", \
	R"json( "HICWHS_KA": [0.0, 0.872767843365959, 1.74553568673192, 2.61830353009788],
	        "HICWHS_KD": [0.0, 44.9707701873943, 89.9415403747886, 134.912310562183],
	        "HICWHS_BETA0": 0.0184390384521496,
	        "HICWHS_BETA1": 0.000797098469630127,
	        "HICWHS_NU": [0.0, 10, 20, 30],
	        "HICWHS_QMAX": [0.0, 1000, 2000, 3000]
	)json", \
	R"json( "EXT_HICWHS_KA": [0.0, 0.0, 0.0],
	        "EXT_HICWHS_KA_T": [0.0, 0.872767843365959, 1.74553568673192],
	        "EXT_HICWHS_KA_TT": [0.0, 0.0, 0.0],
	        "EXT_HICWHS_KA_TTT": [0.0, 0.0, 0.0],
	        "EXT_HICWHS_KD": [0.0, 0.0, 0.0],
	        "EXT_HICWHS_KD_T": [0.0, 44.9707701873943, 89.9415403747886],
	        "EXT_HICWHS_KD_TT": [0.0, 0.0, 0.0],
	        "EXT_HICWHS_KD_TTT": [0.0, 0.0, 0.0],
	        "EXT_HICWHS_BETA0": 0.0,
	        "EXT_HICWHS_BETA0_T": 0.0184390384521496,
	        "EXT_HICWHS_BETA0_TT": 0.0,
	        "EXT_HICWHS_BETA0_TTT": 0.0,
	        "EXT_HICWHS_BETA1": 0.0,
	        "EXT_HICWHS_BETA1_T": 0.000797098469630127,
	        "EXT_HICWHS_BETA1_TT": 0.0,
	        "EXT_HICWHS_BETA1_TTT": 0.0,
	        "EXT_HICWHS_NU": [0.0, 0.0, 0.0],
	        "EXT_HICWHS_NU_T": [0.0, 10, 20],
	        "EXT_HICWHS_NU_TT": [0.0, 0.0, 0.0],
	        "EXT_HICWHS_NU_TTT": [0.0, 0.0, 0.0],
	        "EXT_HICWHS_QMAX": [0.0, 0.0, 0.0],
	        "EXT_HICWHS_QMAX_T": [0.0, 1000, 2000],
	        "EXT_HICWHS_QMAX_TT": [0.0, 0.0, 0.0],
	        "EXT_HICWHS_QMAX_TTT": [0.0, 0.0, 0.0]
	)json", \
	R"json( "EXT_HICWHS_KA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICWHS_KA_T": [0.0, 0.872767843365959, 1.74553568673192, 2.61830353009788],
	        "EXT_HICWHS_KA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICWHS_KA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICWHS_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICWHS_KD_T": [0.0, 44.9707701873943, 89.9415403747886, 134.912310562183],
	        "EXT_HICWHS_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICWHS_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICWHS_BETA0": 0.0,
	        "EXT_HICWHS_BETA0_T": 0.0184390384521496,
	        "EXT_HICWHS_BETA0_TT": 0.0,
	        "EXT_HICWHS_BETA0_TTT": 0.0,
	        "EXT_HICWHS_BETA1": 0.0,
	        "EXT_HICWHS_BETA1_T": 0.000797098469630127,
	        "EXT_HICWHS_BETA1_TT": 0.0,
	        "EXT_HICWHS_BETA1_TTT": 0.0,
	        "EXT_HICWHS_NU": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICWHS_NU_T": [0.0, 10, 20, 30],
	        "EXT_HICWHS_NU_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICWHS_NU_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICWHS_QMAX": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICWHS_QMAX_T": [0.0, 1000, 2000, 3000],
	        "EXT_HICWHS_QMAX_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICWHS_QMAX_TTT": [0.0, 0.0, 0.0, 0.0]
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_UNUSED, CADET_COMPARE_BINDING_VS_NONBINDING)

CADET_BINDINGTEST("HIC_CONSTANT_WATER_ACTIVITY", "EXT_HIC_CONSTANT_WATER_ACTIVITY", (0,1,1), (0,1,1,0), (1.0, 2.0, 3.0, 1.0, 1.0), (1.0, 2.0, 3.0, 4.0, 1.0, 1.0), \
	R"json( "HICCWA_KA": [0.0, 0.474361388031419, 0.948722776062837],
	        "HICCWA_KD": [0.0, 2045.88163309217, 4091.763266184343],
	        "HICCWA_BETA0": 0.326934960685602,
	        "HICCWA_BETA1": 0.000221461823367185,
	        "HICCWA_NU": [0.0, 10, 20],
	        "HICCWA_QMAX": [0.0, 10, 20]
	)json", \
	R"json( "HICCWA_KA": [0.0, 0.474361388031419, 0.948722776062837, 1.42308416409426],
	        "HICCWA_KD": [0.0, 2045.88163309217, 4091.763266184343, 6137.64489927651],
	        "HICCWA_BETA0": 0.326934960685602,
	        "HICCWA_BETA1": 0.000221461823367185,
	        "HICCWA_NU": [0.0, 10, 20, 30],
	        "HICCWA_QMAX": [0.0, 10, 20, 30]
	)json", \
	R"json( "EXT_HICCWA_KA": [0.0, 0.0, 0.0],
	        "EXT_HICCWA_KA_T": [0.0, 0.474361388031419, 0.948722776062837],
	        "EXT_HICCWA_KA_TT": [0.0, 0.0, 0.0],
	        "EXT_HICCWA_KA_TTT": [0.0, 0.0, 0.0],
	        "EXT_HICCWA_KD": [0.0, 0.0, 0.0],
	        "EXT_HICCWA_KD_T": [0.0, 2045.88163309217, 4091.7632661843],
	        "EXT_HICCWA_KD_TT": [0.0, 0.0, 0.0],
	        "EXT_HICCWA_KD_TTT": [0.0, 0.0, 0.0],
	        "EXT_HICCWA_BETA0": 0.0,
	        "EXT_HICCWA_BETA0_T": 0.326934960685602,
	        "EXT_HICCWA_BETA0_TT": 0.0,
	        "EXT_HICCWA_BETA0_TTT": 0.0,
	        "EXT_HICCWA_BETA1": 0.0,
	        "EXT_HICCWA_BETA1_T": 0.000221461823367185,
	        "EXT_HICCWA_BETA1_TT": 0.0,
	        "EXT_HICCWA_BETA1_TTT": 0.0,
	        "EXT_HICCWA_NU": [0.0, 0.0, 0.0],
	        "EXT_HICCWA_NU_T": [0.0, 10, 20],
	        "EXT_HICCWA_NU_TT": [0.0, 0.0, 0.0],
	        "EXT_HICCWA_NU_TTT": [0.0, 0.0, 0.0],
	        "EXT_HICCWA_QMAX": [0.0, 0.0, 0.0],
	        "EXT_HICCWA_QMAX_T": [0.0, 10, 20],
	        "EXT_HICCWA_QMAX_TT": [0.0, 0.0, 0.0],
	        "EXT_HICCWA_QMAX_TTT": [0.0, 0.0, 0.0]
	)json", \
	R"json( "EXT_HICCWA_KA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICCWA_KA_T": [0.0, 0.474361388031419, 0.948722776062837, 1.42308416409426],
	        "EXT_HICCWA_KA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICCWA_KA_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICCWA_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICCWA_KD_T": [0.0, 2045.88163309217, 4091.7632661843, 6137.64489927651],
	        "EXT_HICCWA_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICCWA_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICCWA_BETA0": 0.0,
	        "EXT_HICCWA_BETA0_T": 0.326934960685602,
	        "EXT_HICCWA_BETA0_TT": 0.0,
	        "EXT_HICCWA_BETA0_TTT": 0.0,
	        "EXT_HICCWA_BETA1": 0.0,
	        "EXT_HICCWA_BETA1_T": 0.000221461823367185,
	        "EXT_HICCWA_BETA1_TT": 0.0,
	        "EXT_HICCWA_BETA1_TTT": 0.0,
	        "EXT_HICCWA_NU": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICCWA_NU_T": [0.0, 10, 20, 30],
	        "EXT_HICCWA_NU_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICCWA_NU_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICCWA_QMAX": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICCWA_QMAX_T": [0.0, 10, 20, 30],
	        "EXT_HICCWA_QMAX_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICCWA_QMAX_TTT": [0.0, 0.0, 0.0, 0.0]
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_USED, CADET_COMPARE_BINDING_VS_NONBINDING)

	CADET_BINDINGTEST("HIC_UNIFIED", "EXT_HIC_UNIFIED", (0, 0, 1, 1), (0, 0, 1, 1, 0), (1.0, 7.0, 2.0, 3.0, 1.0, 1.0), (1.0, 7.0, 2.0, 3.0, 4.0, 1.0, 1.0), \
		R"json( "HICUNI_KA": [0.0, 0.0, 0.474361388031419, 0.948722776062837],
	        "HICUNI_KA_LIN": [0.0, 0.0, 0.0, 0.0],
	        "HICUNI_KD": [0.0, 0.0, 2045.88163309217, 4091.763266184343],
	        "HICUNI_KS": [0.0, 0.0, 0.0, 0.0],
	        "HICUNI_KP": [0.0, 0.0, 0.5, 0.5],
	        "HICUNI_EPSILON": [0.0, 0.0, 0.5, 0.5],
	        "HICUNI_BETA0": 0.326934960685602,
	        "HICUNI_BETA1": 0.000221461823367185,
	        "HICUNI_NU": [0.0, 0.0, 10, 20],
	        "HICUNI_NU_LIN": [0.0, 0.0, 0.0, 0.0],
	        "HICUNI_QMAX": [0.0, 0.0, 10, 20],
			"HICUNI_REFC1": 7.0
	)json", \
		R"json( "HICUNI_KA": [0.0, 0.0, 0.474361388031419, 0.948722776062837, 1.42308416409426],
	        "HICUNI_KA_LIN": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "HICUNI_KD": [0.0, 0.0, 2045.88163309217, 4091.763266184343, 6137.64489927651],
	        "HICUNI_KS": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "HICUNI_KP": [0.0, 0.0, 0.5, 0.5, 0.5],
	        "HICUNI_EPSILON": [0.0, 0.0, 0.5, 0.5, 0.5],
	        "HICUNI_BETA0": 0.326934960685602,
	        "HICUNI_BETA1": 0.000221461823367185,
	        "HICUNI_NU": [0.0, 0.0, 10, 20, 30],
	        "HICUNI_NU_LIN": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "HICUNI_QMAX": [0.0, 0.0, 10, 20, 30],
			"HICUNI_REFC1": 7.0
	)json", \
	R"json( "EXT_HICUNI_KA": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KA_T": [0.0,0.0,  0.474361388031419, 0.948722776062837],
	        "EXT_HICUNI_KA_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KA_TTT": [0.0, 0.0, 0.0, 0.0],
			"EXT_HICUNI_KA_LIN": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KA_LIN_T": [0.0,0.0,  0.0, 0.0],
	        "EXT_HICUNI_KA_LIN_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KA_LIN_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KD": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KD_T": [0.0, 0.0, 2045.88163309217, 4091.7632661843],
	        "EXT_HICUNI_KD_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KD_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KP": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KP_T": [0.0, 0.0, 0.5, 0.5],
	        "EXT_HICUNI_KP_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KP_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KS": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KS_T": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KS_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KS_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_EPSILON": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_EPSILON_T": [0.0, 0.0, 0.5, 0.5],
	        "EXT_HICUNI_EPSILON_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_EPSILON_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_BETA0": 0.0,
	        "EXT_HICUNI_BETA0_T": 0.326934960685602,
	        "EXT_HICUNI_BETA0_TT": 0.0,
	        "EXT_HICUNI_BETA0_TTT": 0.0,
	        "EXT_HICUNI_BETA1": 0.0,
	        "EXT_HICUNI_BETA1_T": 0.000221461823367185,
	        "EXT_HICUNI_BETA1_TT": 0.0,
	        "EXT_HICUNI_BETA1_TTT": 0.0,
	        "EXT_HICUNI_NU": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_NU_T": [0.0, 0.0, 10, 20],
	        "EXT_HICUNI_NU_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_NU_TTT": [0.0, 0.0, 0.0, 0.0],
			"EXT_HICUNI_NU_LIN": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_NU_LIN_T": [0.0,0.0,  0.0, 0.0],
	        "EXT_HICUNI_NU_LIN_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_NU_LIN_TTT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_QMAX": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_QMAX_T": [0.0, 0.0, 10, 20],
	        "EXT_HICUNI_QMAX_TT": [0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_QMAX_TTT": [0.0, 0.0, 0.0, 0.0],
			"EXT_HICUNI_REFC1": 7.0
	)json", \
		R"json( "EXT_HICUNI_KA": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KA_T": [0.0, 0.0, 0.474361388031419, 0.948722776062837, 1.42308416409426],
	        "EXT_HICUNI_KA_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KA_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
			"EXT_HICUNI_KA_LIN": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KA_LIN_T": [0.0,0.0, 0.0,  0.0, 0.0],
	        "EXT_HICUNI_KA_LIN_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KA_LIN_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KD": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KD_T": [0.0, 0.0, 2045.88163309217, 4091.7632661843, 6137.64489927651],
	        "EXT_HICUNI_KD_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KD_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KP": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KP_T": [0.0, 0.0, 0.5, 0.5, 0.5],
	        "EXT_HICUNI_KP_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KP_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KS": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KS_T": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KS_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_KS_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_EPSILON": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_EPSILON_T": [0.0, 0.0, 0.5, 0.5, 0.5],
	        "EXT_HICUNI_EPSILON_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_EPSILON_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_BETA0": 0.0,
	        "EXT_HICUNI_BETA0_T": 0.326934960685602,
	        "EXT_HICUNI_BETA0_TT": 0.0,
	        "EXT_HICUNI_BETA0_TTT": 0.0,
	        "EXT_HICUNI_BETA1": 0.0,
	        "EXT_HICUNI_BETA1_T": 0.000221461823367185,
	        "EXT_HICUNI_BETA1_TT": 0.0,
	        "EXT_HICUNI_BETA1_TTT": 0.0,
	        "EXT_HICUNI_NU": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_NU_T": [0.0, 0.0, 10, 20, 30],
	        "EXT_HICUNI_NU_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_NU_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
			"EXT_HICUNI_NU_LIN": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_NU_LIN_T": [0.0,0.0, 0.0,  0.0, 0.0],
	        "EXT_HICUNI_NU_LIN_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_NU_LIN_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_QMAX": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_QMAX_T": [0.0, 0.0, 10, 20, 30],
	        "EXT_HICUNI_QMAX_TT": [0.0, 0.0, 0.0, 0.0, 0.0],
	        "EXT_HICUNI_QMAX_TTT": [0.0, 0.0, 0.0, 0.0, 0.0],
			"EXT_HICUNI_REFC1": 7.0
	)json", \
		1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_USED, CADET_COMPARE_BINDING_VS_NONBINDING)
CADET_BINDINGTEST("AFFINITY_COMPLEX_TITRATION", "EXT_AFFINITY_COMPLEX_TITRATION", (0, 1), (0, 0, 1), (5.5, 0.06666667, 0.0), (5.5, 0.1, 0.06666667, 0.0), \
	R"json( "ACT_KA": [1.0, 1386.9],
	        "ACT_KD": [1.0, 1.0],
	        "ACT_QMAX": [0.0000000001, 10.7439614],
	        "ACT_ETAA": [0.0, 1.81],
	        "ACT_ETAG": [0.0, 2.28],
	        "ACT_PKAA": [0.0, 2.07],
            "ACT_PKAG": [0.0, 5.29]
	)json", \
	R"json( "ACT_KA": [1.0, 1.0, 1386.9],
	        "ACT_KD": [1.0, 1.0, 1.0],
	        "ACT_QMAX": [0.0000000001, 0.0000000001, 10.7439614],
	        "ACT_ETAA": [0.0, 0.0, 1.81],
	        "ACT_ETAG": [0.0, 0.0, 2.28],
	        "ACT_PKAA": [0.0, 0.0, 2.07],
            "ACT_PKAG": [0.0, 0.0, 5.29]
	)json", \
	R"json( "EXT_ACT_KA": [0.0, 0.0],
	        "EXT_ACT_KA_T": [1.0, 1386.9],
	        "EXT_ACT_KA_TT": [0.0, 0.0],
	        "EXT_ACT_KA_TTT": [0.0, 0.0],
	        "EXT_ACT_KD": [0.0, 0.0],
	        "EXT_ACT_KD_T": [1.0, 1.0],
	        "EXT_ACT_KD_TT": [0.0, 0.0],
	        "EXT_ACT_KD_TTT": [0.0, 0.0],
	        "EXT_ACT_QMAX": [0.0, 0.0],
	        "EXT_ACT_QMAX_T": [0.0000000001, 10.7439614],
	        "EXT_ACT_QMAX_TT": [0.0, 0.0],
	        "EXT_ACT_QMAX_TTT": [0.0, 0.0],
	        "EXT_ACT_ETAA": [0.0, 0.0],
	        "EXT_ACT_ETAA_T": [0.0, 1.81],
	        "EXT_ACT_ETAA_TT": [0.0, 0.0],
	        "EXT_ACT_ETAA_TTT": [0.0, 0.0],
	        "EXT_ACT_ETAG": [0.0, 0.0],
	        "EXT_ACT_ETAG_T": [0.0, 2.28],
	        "EXT_ACT_ETAG_TT": [0.0, 0.0],
	        "EXT_ACT_ETAG_TTT": [0.0, 0.0],
	        "EXT_ACT_PKAA": [0.0, 0.0],
	        "EXT_ACT_PKAA_T": [0.0, 2.07],
	        "EXT_ACT_PKAA_TT": [0.0, 0.0],
	        "EXT_ACT_PKAA_TTT": [0.0, 0.0],
	        "EXT_ACT_PKAG": [0.0, 0.0],
	        "EXT_ACT_PKAG_T": [0.0, 5.29],
	        "EXT_ACT_PKAG_TT": [0.0, 0.0],
	        "EXT_ACT_PKAG_TTT": [0.0, 0.0]
	)json", \
	R"json( "EXT_ACT_KA": [0.0, 0.0, 0.0],
	        "EXT_ACT_KA_T": [1.0, 1.0, 1386.9],
	        "EXT_ACT_KA_TT": [0.0, 0.0, 0.0],
	        "EXT_ACT_KA_TTT": [0.0, 0.0, 0.0],
	        "EXT_ACT_KD": [0.0, 0.0, 0.0],
	        "EXT_ACT_KD_T": [1.0, 1.0, 1.0],
	        "EXT_ACT_KD_TT": [0.0, 0.0, 0.0],
	        "EXT_ACT_KD_TTT": [0.0, 0.0, 0.0],
	        "EXT_ACT_QMAX": [0.0, 0.0, 0.0],
	        "EXT_ACT_QMAX_T": [0.0000000001, 0.0000000001, 10.7439614],
	        "EXT_ACT_QMAX_TT": [0.0, 0.0, 0.0],
	        "EXT_ACT_QMAX_TTT": [0.0, 0.0, 0.0],
	        "EXT_ACT_ETAA": [0.0, 0.0, 0.0],
	        "EXT_ACT_ETAA_T": [0.0, 0.0, 1.81],
	        "EXT_ACT_ETAA_TT": [0.0, 0.0, 0.0],
	        "EXT_ACT_ETAA_TTT": [0.0, 0.0, 0.0],
	        "EXT_ACT_ETAG": [0.0, 0.0, 0.0],
	        "EXT_ACT_ETAG_T": [0.0, 0.0, 2.28],
	        "EXT_ACT_ETAG_TT": [0.0, 0.0, 0.0],
	        "EXT_ACT_ETAG_TTT": [0.0, 0.0, 0.0],
	        "EXT_ACT_PKAA": [0.0, 0.0, 0.0],
	        "EXT_ACT_PKAA_T": [0.0, 0.0, 2.07],
	        "EXT_ACT_PKAA_TT": [0.0, 0.0, 0.0],
	        "EXT_ACT_PKAA_TTT": [0.0, 0.0, 0.0],
	        "EXT_ACT_PKAG": [0.0, 0.0, 0.0],
	        "EXT_ACT_PKAG_T": [0.0, 0.0, 5.29],
	        "EXT_ACT_PKAG_TT": [0.0, 0.0, 0.0],
	        "EXT_ACT_PKAG_TTT": [0.0, 0.0, 0.0]
	)json", \
	1e-10, 1e-10, CADET_NONBINDING_LIQUIDPHASE_COMP_USED, CADET_COMPARE_BINDING_VS_NONBINDING)

TEST_CASE("BI_STERIC_MASS_ACTION consistent initialization of salt with unequal binding site types", "[BindingModel],[BiSMA],[ConsistentInit],[CI]")
{
	// Salt and one protein on two binding site types that differ in capacity, charge and steric factor.
	// The bound states are ordered q_{comp,site} with the site index running fastest, so the state is
	// (c_0, c_1, q_{0,A}, q_{0,B}, q_{1,A}, q_{1,B}).
	const unsigned int nBound[] = {2, 2};
	char const* const config = R"json({
		"BISMA_KA": [0.0, 1.0, 0.0, 1.0],
		"BISMA_KD": [0.0, 1.0, 0.0, 1.0],
		"BISMA_NU": [0.0, 10.0, 0.0, 8.0],
		"BISMA_SIGMA": [0.0, 150.0, 0.0, 120.0],
		"BISMA_LAMBDA": [600.0, 400.0],
		"BISMA_REFC0": [1000.0, 1000.0],
		"BISMA_REFQ": [600.0, 400.0]
	})json";

	cadet::test::binding::ConfiguredBindingModel cbm = cadet::test::binding::ConfiguredBindingModel::create("BI_STERIC_MASS_ACTION", sizeof(nBound) / sizeof(unsigned int), nBound, true, config);

	double state[] = {50.0, 0.1, 0.0, 0.0, 12.0, 5.0};
	double* const q = state + cbm.nComp();

	REQUIRE(cbm.model().preConsistentInitialState(0.0, 0u, cadet::ColumnPosition{0.0, 0.0, 0.0}, q, state, cbm.buffer()));

	// Each site type has to use its own protein bound state: q_{0,A} = Lambda^A - nu_1^A q_{1,A} and
	// q_{0,B} = Lambda^B - nu_1^B q_{1,B}, with nu_0 defaulted to 1 for both sites
	CHECK(q[0] == Approx(600.0 - 10.0 * 12.0).margin(1e-12));
	CHECK(q[1] == Approx(400.0 - 8.0 * 5.0).margin(1e-12));

	// The salt fluxes are the algebraic equations the time integrator restarts a section from, so they
	// have to vanish at the state the consistent initialization hands back
	double residual[] = {1.0, 1.0, 1.0, 1.0};
	REQUIRE(cbm.model().flux(0.0, 0u, cadet::ColumnPosition{0.0, 0.0, 0.0}, q, state, residual, cbm.buffer()) == 0);
	CHECK(residual[0] == Approx(0.0).margin(1e-12));
	CHECK(residual[1] == Approx(0.0).margin(1e-12));

	// postConsistentInitialState writes the final value, so it has to agree
	double stateAfter[] = {50.0, 0.1, 1.0e3, -7.0, 12.0, 5.0};
	cbm.model().postConsistentInitialState(0.0, 0u, cadet::ColumnPosition{0.0, 0.0, 0.0}, stateAfter + cbm.nComp(), stateAfter, cbm.buffer());
	CHECK(stateAfter[2] == Approx(q[0]).margin(1e-12));
	CHECK(stateAfter[3] == Approx(q[1]).margin(1e-12));
}

TEST_CASE("BI_STERIC_MASS_ACTION analytic Jacobian vs AD with unequal binding site types", "[Jacobian],[AD],[BindingModel],[BiSMA],[CI]")
{
	const unsigned int nBound[] = {2, 2};
	const double state[] = {50.0, 0.1, 480.0, 360.0, 12.0, 5.0};
	char const* const config = R"json({
		"BISMA_KA": [0.0, 1.0, 0.0, 1.0],
		"BISMA_KD": [0.0, 1.0, 0.0, 1.0],
		"BISMA_NU": [0.0, 10.0, 0.0, 8.0],
		"BISMA_SIGMA": [0.0, 150.0, 0.0, 120.0],
		"BISMA_LAMBDA": [600.0, 400.0],
		"BISMA_REFC0": [1000.0, 1000.0],
		"BISMA_REFQ": [600.0, 400.0]
	})json";

	cadet::test::binding::testJacobianAD("BI_STERIC_MASS_ACTION", sizeof(nBound) / sizeof(unsigned int), nBound, true, config, state, true);
}

TEST_CASE("IS_KINETIC has the same meaning as a scalar and as a per-state array", "[BindingModel],[CI]")
{
	// 1 selects kinetic and 0 quasi-stationary binding, whether given once or per bound state
	const unsigned int nBound[] = {1, 1};
	const unsigned int nComp = sizeof(nBound) / sizeof(unsigned int);
	char const* const config = R"json({
		"MCL_KA": [1.0, 2.0],
		"MCL_KD": [1.0, 1.0],
		"MCL_QMAX": [10.0, 10.0]
	})json";

	const auto quasiStationarity = [&](const cadet::test::binding::ConfiguredBindingModel& cbm)
	{
		int const* const flags = cbm.model().reactionQuasiStationarity();
		return std::vector<int>(flags, flags + nComp);
	};

	SECTION("Scalar")
	{
		const cadet::test::binding::ConfiguredBindingModel kinetic = cadet::test::binding::ConfiguredBindingModel::create("MULTI_COMPONENT_LANGMUIR", nComp, nBound, true, config);
		CHECK(quasiStationarity(kinetic) == std::vector<int>{0, 0});

		const cadet::test::binding::ConfiguredBindingModel equilibrium = cadet::test::binding::ConfiguredBindingModel::create("MULTI_COMPONENT_LANGMUIR", nComp, nBound, false, config);
		CHECK(quasiStationarity(equilibrium) == std::vector<int>{1, 1});
	}

	SECTION("Per bound state")
	{
		const int allKinetic[] = {1, 1};
		const cadet::test::binding::ConfiguredBindingModel kinetic = cadet::test::binding::ConfiguredBindingModel::create("MULTI_COMPONENT_LANGMUIR", nComp, nBound, allKinetic, config);
		CHECK(quasiStationarity(kinetic) == std::vector<int>{0, 0});
		CHECK(kinetic.model().hasDynamicReactions());
		CHECK_FALSE(kinetic.model().hasQuasiStationaryReactions());

		const int mixed[] = {1, 0};
		const cadet::test::binding::ConfiguredBindingModel mixedModel = cadet::test::binding::ConfiguredBindingModel::create("MULTI_COMPONENT_LANGMUIR", nComp, nBound, mixed, config);
		CHECK(quasiStationarity(mixedModel) == std::vector<int>{0, 1});
	}
}

TEST_CASE("COLLOIDAL_PARTICLE_ADSORPTION Jacobian vs AD pH only", "[Jacobian],[AD],[BindingModel],[CPA],[CI]")
{
	// Minimal case: 2 components (pH, protein), nBound = {0, 1}
	// state: [yCp_proton, yCp_protein, q_protein]
	// yCp_proton = 10^-pH / 1e-3 = 1e-2 mol/m^3 at pH 5, q_v ~ 1.5 mol/m^3 (Theta ~ 0.4)
	const unsigned int nBound[] = {0, 1};
	const double state[] = {1e-2, 0.05, 1.5};
	char const* const config = R"json({
		"CPA_TEMPERATURE": 298.15,
		"CPA_IONIC_STRENGTH": 100.0,
		"CPA_PERMITTIVITY": 78.3,
		"CPA_LIGAND_DENSITY": 2.89e-6,
		"CPA_LIGAND_CHARGE_FULL": 0.0,
		"CPA_LIGAND_PK": 2.3,
		"CPA_PROTON_IDX": 0,
		"CPA_SPECIFIC_SURFACE_AREA": [0.0, 0.22e9],
		"CPA_RADIUS": [0.0, 5.5e-9],
		"CPA_LAT_CHARGE": [0.0, 19.07],
		"CPA_EFFECTIVE_CHARGE_COEF": [0.0, 80.45, 0.0, 0.0, 0.0, 0.0],
		"CPA_PH_REF": 5.0,
		"CPA_DELTA_REF": [0.0, 0.012589254117941675],
		"CPA_DELTA_LIN": [0.0, 0.0],
		"CPA_KKIN": [0.0, 1.0]
	})json";
	cadet::test::binding::testJacobianAD("COLLOIDAL_PARTICLE_ADSORPTION", sizeof(nBound) / sizeof(unsigned int), nBound, true, config, state, true, 0.0, 1e-6, 0.0);
	const double clampedPHState[] = {1e-12, 0.05, 1.5};
	cadet::test::binding::testJacobianAD("COLLOIDAL_PARTICLE_ADSORPTION", sizeof(nBound) / sizeof(unsigned int), nBound, true, config, clampedPHState, true, 0.0, 1e-6, 0.0);

}

TEST_CASE("COLLOIDAL_PARTICLE_ADSORPTION external function consistency", "[ExternalFunction],[EXT_COLLOIDAL_PARTICLE_ADSORPTION],[BindingModel],[CPA],[CI]")
{
	// The externally dependent variant has to reduce to the normal one when the full parameter value
	// is put into the linear coefficient and the external profile evaluates to T = 1
	const unsigned int nBound[] = {0, 1};
	const double state[] = {1e-2, 0.05, 1.5};
	char const* const config = R"json({
		"CPA_TEMPERATURE": 298.15,
		"CPA_IONIC_STRENGTH": 100.0,
		"CPA_PERMITTIVITY": 78.3,
		"CPA_LIGAND_DENSITY": 2.89e-6,
		"CPA_LIGAND_CHARGE_FULL": 0.0,
		"CPA_LIGAND_PK": 2.3,
		"CPA_PROTON_IDX": 0,
		"CPA_SPECIFIC_SURFACE_AREA": [0.0, 0.22e9],
		"CPA_RADIUS": [0.0, 5.5e-9],
		"CPA_LAT_CHARGE": [0.0, 19.07],
		"CPA_EFFECTIVE_CHARGE_COEF": [0.0, 80.45, 0.0, 0.0, 0.0, 0.0],
		"CPA_PH_REF": 5.0,
		"CPA_DELTA_REF": [0.0, 0.012589254117941675],
		"CPA_DELTA_LIN": [0.0, 0.0],
		"CPA_KKIN": [0.0, 1.0],
		"EXT_CPA_TEMPERATURE": 0.0, "EXT_CPA_TEMPERATURE_T": 298.15, "EXT_CPA_TEMPERATURE_TT": 0.0, "EXT_CPA_TEMPERATURE_TTT": 0.0,
		"EXT_CPA_IONIC_STRENGTH": 0.0, "EXT_CPA_IONIC_STRENGTH_T": 100.0, "EXT_CPA_IONIC_STRENGTH_TT": 0.0, "EXT_CPA_IONIC_STRENGTH_TTT": 0.0,
		"EXT_CPA_PERMITTIVITY": 0.0, "EXT_CPA_PERMITTIVITY_T": 78.3, "EXT_CPA_PERMITTIVITY_TT": 0.0, "EXT_CPA_PERMITTIVITY_TTT": 0.0,
		"EXT_CPA_LIGAND_DENSITY": 0.0, "EXT_CPA_LIGAND_DENSITY_T": 2.89e-6, "EXT_CPA_LIGAND_DENSITY_TT": 0.0, "EXT_CPA_LIGAND_DENSITY_TTT": 0.0,
		"EXT_CPA_LIGAND_CHARGE_FULL": 0.0, "EXT_CPA_LIGAND_CHARGE_FULL_T": 0.0, "EXT_CPA_LIGAND_CHARGE_FULL_TT": 0.0, "EXT_CPA_LIGAND_CHARGE_FULL_TTT": 0.0,
		"EXT_CPA_LIGAND_PK": 0.0, "EXT_CPA_LIGAND_PK_T": 2.3, "EXT_CPA_LIGAND_PK_TT": 0.0, "EXT_CPA_LIGAND_PK_TTT": 0.0,
		"EXT_CPA_SPECIFIC_SURFACE_AREA": [0.0, 0.0], "EXT_CPA_SPECIFIC_SURFACE_AREA_T": [0.0, 0.22e9], "EXT_CPA_SPECIFIC_SURFACE_AREA_TT": [0.0, 0.0], "EXT_CPA_SPECIFIC_SURFACE_AREA_TTT": [0.0, 0.0],
		"EXT_CPA_RADIUS": [0.0, 0.0], "EXT_CPA_RADIUS_T": [0.0, 5.5e-9], "EXT_CPA_RADIUS_TT": [0.0, 0.0], "EXT_CPA_RADIUS_TTT": [0.0, 0.0],
		"EXT_CPA_LAT_CHARGE": [0.0, 0.0], "EXT_CPA_LAT_CHARGE_T": [0.0, 19.07], "EXT_CPA_LAT_CHARGE_TT": [0.0, 0.0], "EXT_CPA_LAT_CHARGE_TTT": [0.0, 0.0],
		"EXT_CPA_PH_REF": 0.0, "EXT_CPA_PH_REF_T": 5.0, "EXT_CPA_PH_REF_TT": 0.0, "EXT_CPA_PH_REF_TTT": 0.0,
		"EXT_CPA_DELTA_REF": [0.0, 0.0], "EXT_CPA_DELTA_REF_T": [0.0, 0.012589254117941675], "EXT_CPA_DELTA_REF_TT": [0.0, 0.0], "EXT_CPA_DELTA_REF_TTT": [0.0, 0.0],
		"EXT_CPA_DELTA_LIN": [0.0, 0.0], "EXT_CPA_DELTA_LIN_T": [0.0, 0.0], "EXT_CPA_DELTA_LIN_TT": [0.0, 0.0], "EXT_CPA_DELTA_LIN_TTT": [0.0, 0.0],
		"EXT_CPA_KKIN": [0.0, 0.0], "EXT_CPA_KKIN_T": [0.0, 1.0], "EXT_CPA_KKIN_TT": [0.0, 0.0], "EXT_CPA_KKIN_TTT": [0.0, 0.0]
	})json";

	cadet::test::binding::testNormalExternalConsistency("COLLOIDAL_PARTICLE_ADSORPTION", "EXT_COLLOIDAL_PARTICLE_ADSORPTION", sizeof(nBound) / sizeof(unsigned int), nBound, true, config, state);
}

TEST_CASE("COLLOIDAL_PARTICLE_ADSORPTION Jacobian vs AD with salt component", "[Jacobian],[AD],[BindingModel],[CPA],[CI]")
{
	// 3 components: pH (idx 0), salt (idx 1), protein (idx 2), nBound = {0, 0, 1}
	// state: [yCp_pH, yCp_salt, yCp_protein, q_protein]
	const unsigned int nBound[] = {0, 0, 1};
	const double state[] = {1e-2, 100.0, 0.05, 1.5};
	char const* const config = R"json({
		"CPA_TEMPERATURE": 298.15,
		"CPA_IONIC_STRENGTH": 100.0,
		"CPA_PERMITTIVITY": 78.3,
		"CPA_LIGAND_DENSITY": 2.89e-6,
		"CPA_LIGAND_CHARGE_FULL": 0.0,
		"CPA_LIGAND_PK": 2.3,
		"CPA_PROTON_IDX": 0,
		"CPA_SPECIFIC_SURFACE_AREA": [0.0, 0.0, 0.22e9],
		"CPA_RADIUS": [0.0, 0.0, 5.5e-9],
		"CPA_LAT_CHARGE": [0.0, 0.0, 19.07],
		"CPA_EFFECTIVE_CHARGE_COEF": [0.0, 0.0, 80.45, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
		"CPA_PH_REF": 5.0,
		"CPA_DELTA_REF": [0.0, 0.0, 0.012589254117941675],
		"CPA_DELTA_LIN": [0.0, 0.0, 0.0],
		"CPA_KKIN": [0.0, 0.0, 1.0]
	})json";
	cadet::test::binding::testJacobianAD("COLLOIDAL_PARTICLE_ADSORPTION", sizeof(nBound) / sizeof(unsigned int), nBound, true, config, state, true, 0.0, 1e-6, 0.0);
}

TEST_CASE("COLLOIDAL_PARTICLE_ADSORPTION rapid-equilibrium Jacobian with two proteins", "[Jacobian],[AD],[BindingModel],[CPA],[CI]")
{
	// Four polynomial-order rows with one coefficient per component
	const unsigned int nBound[] = {0, 0, 1, 1};
	const double state[] = {1e-2, 100.0, 0.05, 0.035, 0.6, 0.35};
	char const* const config = R"json({
		"CPA_TEMPERATURE": 298.15,
		"CPA_IONIC_STRENGTH": 100.0,
		"CPA_PERMITTIVITY": 78.3,
		"CPA_LIGAND_DENSITY": 2.89e-6,
		"CPA_LIGAND_CHARGE_FULL": 0.0,
		"CPA_LIGAND_PK": 2.3,
		"CPA_PROTON_IDX": 0,
		"CPA_IONIC_VALENCE": [1, 1, 0, 0],
		"CPA_SPECIFIC_SURFACE_AREA": [0.0, 0.0, 0.22e9, 0.18e9],
		"CPA_RADIUS": [0.0, 0.0, 5.5e-9, 6.5e-9],
		"CPA_LAT_CHARGE": [0.0, 0.0, 19.07, 14.2],
		"CPA_EFFECTIVE_CHARGE_COEF": [0.0, 0.0, 80.45, 55.0, 0.0, 0.0, 5.0, 3.0, 0.0, 0.0, 0.1, 0.2, 0.0, 0.0, 0.015, -0.01],
		"CPA_PH_REF": 5.0,
		"CPA_DELTA_REF": [0.0, 0.0, 0.012589254117941675, 0.0199526231496888],
		"CPA_DELTA_LIN": [0.0, 0.0, 0.5, -0.25],
		"CPA_KKIN": [0.0, 0.0, 0.0, 0.0]
	})json";

	cadet::test::binding::ConfiguredBindingModel cbm = cadet::test::binding::ConfiguredBindingModel::create("COLLOIDAL_PARTICLE_ADSORPTION", sizeof(nBound) / sizeof(unsigned int), nBound, false, config);
	const std::unordered_map<cadet::ParameterId, double> parameters = cbm.model().getAllParameterValues();
	CHECK(parameters.at(cadet::makeParamId("CPA_EFFECTIVE_CHARGE_COEF", 0, 2, 0, cadet::BoundStateIndep, 0, cadet::SectionIndep)) == 80.45);
	CHECK(parameters.at(cadet::makeParamId("CPA_EFFECTIVE_CHARGE_COEF", 0, 2, 0, cadet::BoundStateIndep, 1, cadet::SectionIndep)) == 5.0);
	CHECK(parameters.at(cadet::makeParamId("CPA_EFFECTIVE_CHARGE_COEF", 0, 2, 0, cadet::BoundStateIndep, 3, cadet::SectionIndep)) == 0.015);
	CHECK(parameters.at(cadet::makeParamId("CPA_EFFECTIVE_CHARGE_COEF", 0, 3, 0, cadet::BoundStateIndep, 3, cadet::SectionIndep)) == -0.01);
	CHECK(cbm.model().hasQuasiStationaryReactions());
	CHECK_FALSE(cbm.model().hasDynamicReactions());
	CHECK(cbm.model().reactionQuasiStationarity()[0]);
	CHECK(cbm.model().reactionQuasiStationarity()[1]);

	double residual[] = {0.0, 0.0};
	REQUIRE(cbm.model().flux(1.0, 0u, cadet::ColumnPosition{0.0, 0.0, 0.0}, state + cbm.nComp(), state, residual, cbm.buffer()) == 0);
	CHECK(residual[0] != 0.0);
	CHECK(residual[1] != 0.0);

	cadet::linalg::DenseMatrix jacobian;
	jacobian.resize(cbm.nComp() + cbm.numBoundStates(), cbm.nComp() + cbm.numBoundStates());
	cbm.model().analyticJacobian(1.0, 0u, cadet::ColumnPosition{0.0, 0.0, 0.0}, state + cbm.nComp(), cbm.nComp(), jacobian.row(cbm.nComp()), cbm.buffer());
	CHECK(jacobian.native(cbm.nComp(), cbm.nComp() + 1) != 0.0);
	CHECK(jacobian.native(cbm.nComp() + 1, cbm.nComp()) != 0.0);

	cadet::test::binding::testJacobianAD("COLLOIDAL_PARTICLE_ADSORPTION", sizeof(nBound) / sizeof(unsigned int), nBound, false, config, state, true, 0.0, 1e-9, 1e-10);
	const double clampedActivityState[] = {1e-12, 100.0, 0.05, 0.035, 0.6, 0.35};
	cadet::test::binding::testJacobianAD("COLLOIDAL_PARTICLE_ADSORPTION", sizeof(nBound) / sizeof(unsigned int), nBound, false, config, clampedActivityState, true, 0.0, 1e-9, 1e-10);
}
