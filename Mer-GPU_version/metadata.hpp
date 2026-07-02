//////////////////////////
// metadata.hpp
//////////////////////////
// 
// Constants and metadata structures
//
// Author: Julian Adamek (Université de Genève & Observatoire de Paris & Queen Mary University of London & Universität Zürich)
//
// Last modified: February 2025
//
//////////////////////////

#ifndef METADATA_HEADER
#define METADATA_HEADER

#include <cstdint> 

#define GEVOLUTION_VERSION 2.0

#ifndef GRADIENT_ORDER
#define GRADIENT_ORDER 1
#endif

#ifndef MAX_OUTPUTS
#define MAX_OUTPUTS 512
#endif

#ifndef PARAM_MAX_LENGTH
#define PARAM_MAX_LENGTH 512
#endif

#ifndef PARAM_MAX_LINESIZE
#define PARAM_MAX_LINESIZE 1024
#endif

#ifndef MAX_INTERSECTS
#define MAX_INTERSECTS 12
#endif

#ifndef LIGHTCONE_IDCHECK_ZONE
#define LIGHTCONE_IDCHECK_ZONE 0.05
#endif

#define LIGHTCONE_PHI_OFFSET 0
#define LIGHTCONE_CHI_OFFSET 1
#define LIGHTCONE_B_OFFSET   2
#define LIGHTCONE_HIJ_OFFSET 5
#define LIGHTCONE_MAX_FIELDS 10

#ifndef MAX_PCL_SPECIES
#define MAX_PCL_SPECIES 6
#endif

#ifndef CYCLE_INFO_INTERVAL
#define CYCLE_INFO_INTERVAL 10
#endif

#define MASK_PHI    1
#define MASK_CHI    2
#define MASK_POT    4
#define MASK_B      8
#define MASK_T00    16
#define MASK_TIJ    32
#define MASK_RBARE  64
#define MASK_HIJ    128
#define MASK_P      256
#define MASK_GADGET 512
#define MASK_PCLS   1024
#define MASK_XSPEC  2048
#define MASK_DELTA  4096
#define MASK_DBARE  8192
#define MASK_MULTI  16384
#define MASK_VEL    32768
// SMG / Mercury output masks
#define MASK_PI_K              65536
#define MASK_ZETA              131072
#define MASK_T_SMG             262144
#define MASK_DELTA_SMG         524288
#define MASK_PHI_PRIME         1048576
#define MASK_DELTASMG_DELTA    2097152
#define MASK_HIJPRIME          4194304
#define MASK_HIJPRIMENORM      8388608
#define MASK_DELTA_SMG_HICLASS 16777216
//SMG

#define ICFLAG_CORRECT_DISPLACEMENT 1
#define ICFLAG_KSPHERE              2

// Identifiers for IC generator modules
#define ICGEN_BASIC                 0
#define ICGEN_READ_FROM_DISK        1
#ifdef ICGEN_PREVOLUTION
#undef ICGEN_PREVOLUTION
#define ICGEN_PREVOLUTION           2
#endif
#ifdef ICGEN_SONG
#undef ICGEN_SONG
#define ICGEN_SONG                  3
#define ICGEN_RELIC				    3
#endif
#ifdef ICGEN_RELIC
#undef ICGEN_RELIC
#define ICGEN_RELIC                 3
#define ICGEN_SONG				    3
#endif
#ifdef ICGEN_FALCONIC
#undef ICGEN_FALCONIC
#define ICGEN_FALCONIC              4
#endif

#define VECTOR_PARABOLIC            0
#define VECTOR_ELLIPTIC             1

// Physical constants
#define C_PLANCK_LAW      4.48147e-7    // omega_g / (T_cmb [K])^4
#define C_BOLTZMANN_CST   8.61733e-5    // Boltzmann constant [eV/K]
#define C_SPEED_OF_LIGHT  2997.92458    // speed of light [100 km/s]
#define C_RHO_CRIT        2.77459457e11 // critical density [M_sun h^2 / Mpc^3]
#define C_FD_NORM         1.80308535    // Integral[q*q/(exp(q)+1), 0, infinity]

// default physical parameters (used in parser.hpp)
#define P_HUBBLE          0.67556       // default value for h
#define P_T_NCDM          0.71611       // default value for T_ncdm
#define P_NCDM_MASS_OMEGA 93.14         // m_ncdm / omega_ncdm [eV]
#define P_N_UR            3.046         // default value for N_ur (= N_eff)
#define P_SPECTRAL_AMP    2.215e-9      // default value for A_s
#define P_SPECTRAL_INDEX  0.9619        // default value for n_s
#define P_PIVOT_SCALE     0.05          // default pivot scale [Mpc^-1]

#ifndef GADGET_LENGTH_CONVERSION
#define GADGET_LENGTH_CONVERSION 0.001  // Gadget length unit in Mpc / h
#endif
#ifndef GADGET_MASS_CONVERSION
#define GADGET_MASS_CONVERSION 1.0e10   // Gadget mass unit in M_sun / h
#endif
#ifndef GADGET_VELOCITY_CONVERSION
#define GADGET_VELOCITY_CONVERSION 3.335640952e-6  // Gadget velocity unit / speed of light
#endif
#ifndef GADGET_ID_BYTES
#define GADGET_ID_BYTES 8
#endif

#ifndef PCL_EXTRA_CAPACITY
#define PCL_EXTRA_CAPACITY 65536        // extra capacity for particle handler
#endif

#ifndef STACK_ALLOCATION_LIMIT
#define STACK_ALLOCATION_LIMIT 9216    // stack allocation limit for fast arrays
#endif

#ifdef EXTERNAL_IO
#ifndef NUMBER_OF_IO_FILES
#define NUMBER_OF_IO_FILES 4
#endif
#endif

// color escape sequences for terminal highlighting (enable with -DCOLORTERMINAL)
#ifdef COLORTERMINAL
#define COLORTEXT_WHITE     "\033[37;1m"
#define COLORTEXT_CYAN      "\033[36;1m"
#define COLORTEXT_GREEN     "\033[32;1m"
#define COLORTEXT_RED       "\033[31;1m"
#define COLORTEXT_YELLOW    "\033[33;1m"
#define COLORTEXT_BLUE     "\033[1;34m"
#define COLORTEXT_RESET     "\033[0m"
#define COLORTEXT_LIGHT_BROWN "\033[33m"
#else
#define COLORTEXT_WHITE       ""
#define COLORTEXT_CYAN        ""
#define COLORTEXT_GREEN       ""
#define COLORTEXT_RED         ""
#define COLORTEXT_YELLOW      ""
#define COLORTEXT_BLUE        ""
#define COLORTEXT_RESET       ""
#define COLORTEXT_LIGHT_BROWN ""
#endif

// header structure for GADGET-2 files [V. Springel, N. Yoshida, and S.D. White, New Astron. 6 (2001) 79
// and V. Springel, Mon. Not. R. Astron. Soc. 364 (2005) 1105]

#ifndef GADGET2_HEADER
#define GADGET2_HEADER
struct gadget2_header
{
	uint32_t npart[6];
	double mass[6];
	double time;
	double redshift;
	int32_t flag_sfr;
	int32_t flag_feedback;
	uint32_t npartTotal[6];
	int32_t flag_cooling;
	int32_t num_files;
	double BoxSize;
	double Omega0;
	double OmegaLambda;
	double HubbleParam;
	int32_t flag_age;
	int32_t flag_metals;
	uint32_t npartTotalHW[6];
	char fill[256 - 6 * 4 - 6 * 8 - 2 * 8 - 2 * 4 - 6 * 4 - 2 * 4 - 4 * 8 - 2 * 4 - 6 * 4]; /* fills to 256 Bytes */
};
#endif

#ifdef HAVE_HEALPIX
#include "chealpix.h"
#ifndef PIXBUFFER
#define PIXBUFFER 1048576
#endif

struct healpix_header
{
	uint32_t Nside;
	uint32_t Npix;
	uint32_t precision;
	uint32_t Ngrid;
	double direction[3];
	double distance;
	double boxsize;
	uint32_t Nside_ring;
	char fill[256 - 5 * 4 - 5 * 8]; /* fills to 256 Bytes */
};
#endif

#ifdef HAVE_CLASS
#include <gsl/gsl_spline.h>
#endif

struct lightcone_geometry
{
	double vertex[3];
	double z;
	double direction[3];
	double opening;
	double distance[2];
};

struct metadata
{
	int numpts;
	int downgrade_factor;
	long numpcl[MAX_PCL_SPECIES];
	int tracer_factor[MAX_PCL_SPECIES];
	int baryon_flag;
	int gr_flag;
	int vector_flag;
	int radiation_flag;
	int fluid_flag;
	int out_pk;
	int out_snapshot;
	int out_lightcone[MAX_OUTPUTS];
	int num_pk;
	int numbins;
	int num_snapshot;
	int num_lightcone;
	int num_restart;
	int Nside[MAX_OUTPUTS][2];
	int num_IDlogs;
	int IDlog_mapping[MAX_OUTPUTS];
	double Cf;
	double movelimit;
	double steplimit;
	double boxsize;
	double wallclocklimit;
	double pixelfactor[MAX_OUTPUTS];
	double shellfactor[MAX_OUTPUTS];
	double covering[MAX_OUTPUTS];
	double z_in;
	double z_snapshot[MAX_OUTPUTS];
	double z_pk[MAX_OUTPUTS];
	double z_restart[MAX_OUTPUTS];
	double z_switch_deltarad;
	double z_switch_linearchi;
	double z_switch_deltancdm[MAX_PCL_SPECIES-2];
	double z_switch_Bncdm[MAX_PCL_SPECIES-2];
	lightcone_geometry lightcone[MAX_OUTPUTS];
	char basename_lightcone[PARAM_MAX_LENGTH];
	char basename_snapshot[PARAM_MAX_LENGTH];
	char basename_pk[PARAM_MAX_LENGTH];
	char basename_generic[PARAM_MAX_LENGTH];
	char output_path[PARAM_MAX_LENGTH];
	char restart_path[PARAM_MAX_LENGTH];
	char basename_restart[PARAM_MAX_LENGTH];
		// SMG part
	int check_bg_file;                             // 0 means there will be no check_bg_file and 1 means a check_bg_file is generated
    int num_snapshot_smg;                         // not too important as it was originally defined for illustrating blowup (only appears here and in parser.hpp)
	int n_smg_numsteps;
	int smg_source_gravity;
	int lcdm_limit_smg;
	int NL_smg;
	int bg_hiclass;

	// Generic snapshot slicing
	int snapshot_2D;
	int snapshot_xcoord;
	int snapshot_thickness;
	// SMG end
};

struct icsettings
{
	int numtile[MAX_PCL_SPECIES];
	int seed;
	int flags;
	int generator;
	int restart_cycle;
	char pclfile[MAX_PCL_SPECIES][PARAM_MAX_LENGTH];
	char pkfile[PARAM_MAX_LENGTH];
	char tkfile[PARAM_MAX_LENGTH];
	char metricfile[3][PARAM_MAX_LENGTH];
	char densityfile[2][PARAM_MAX_LENGTH];
	char velocityfile[2][PARAM_MAX_LENGTH];
	double restart_tau;
	double restart_dtau;
	double restart_version;
	double z_ic;
	double z_relax;
	double Cf;
	double A_s;
	double n_s;
	double k_pivot;
		int IC_smg ;                        // Initial conditions for SMG fields (pi, zeta); 0 is from CLASS, 2 is from HICLASS and 1 is provided by a (separate) file.
	char tk_smg[PARAM_MAX_LENGTH];       // SMG field transfer function, this is only relevant if the IC of SMG is provided by a (separate) file, i.e. IC_smg==1
	                                     //(not relevant in our case; see parser.hpp and settings.ini).
	// SMG end
};

struct cosmology
{
	double Omega_cdm;
	double Omega_b;
	double Omega_m;
	double Omega_Lambda;
	double Omega_fld;
	double w0_fld;
	double wa_fld;
	double cs2_fld;
	double Omega_smg;
	double Omega_g;
	double Omega_ur;
	double Omega_rad;
	double Omega_ncdm[MAX_PCL_SPECIES-2];
	double h;
	double m_ncdm[MAX_PCL_SPECIES-2];
	double T_ncdm[MAX_PCL_SPECIES-2];
	double deg_ncdm[MAX_PCL_SPECIES-2];

	double Xt;
	double g0;
	double g2;
	double g4;
	double phi_i;
	double X_i;


	// SMG part
	int gravity_model;                  // 0 is the propto_omega, 1 is propto_scale, 2 is constant_alphas
	int expansion_model;                // 0 is wowa
	double bg_i[2];
	double Omega_smg0;
	double w_smg;
	double w_a_smg;
	double x_i[5];
  	double x_k;                         // alpha_K_hat, kineticity
  	double x_b;                         // alpha_B_hat, braiding
  	double x_m;
  	double x_t;
  	double M_star_ini;

	int params_time_depend;

	// nkgb model part
	double nkgb_params[3];
	double g;
	double n;
	double Rshift0;
	double tuning_index_smg;

	// galileon model part
	int gravity_submodel;
	double galileon_params[2];
	double xi;
	double c3;

	// Brans-Dicke model parameters
	double brans_dicke_params[4];
	double V0_BD;
	double omega_BD;
	double phi_ini_BD;
	double phip_ini_BD;

	double M_pl_today_smg;
	bool has_M_pl_today_smg;

	bool normalize_G_NR;

	double a_min_stability_test_smg;
	bool has_a_min_stability_test_smg;

	// Monomial quintessence parameters
	double quintessence_monomial_params[4];
	double qmono_N;
	double qmono_V0;
	double qmono_phi_prime_ini;
	double qmono_phi_ini;
	// SMG end

#ifdef HAVE_CLASS
	gsl_spline * H_spline;
	gsl_interp_accel * acc_H_s;

	gsl_spline * Hspline;
	gsl_interp_accel * acc_H;

	gsl_spline * H_prime_spline;
	gsl_interp_accel * acc_H_prime;

	gsl_spline * H_prime_prime_spline;
	gsl_interp_accel * acc_H_prime_prime;

	gsl_spline * rho_cdm_spline;
	gsl_interp_accel * acc_rho_cdm;

	gsl_spline * rho_b_spline;
	gsl_interp_accel * acc_rho_b;

	gsl_spline * rho_g_spline;
	gsl_interp_accel * acc_rho_g;

	gsl_spline * rho_crit_spline;
	gsl_interp_accel * acc_rho_crit;

	gsl_spline * rho_tot_spline;
	gsl_interp_accel * acc_rho_tot;
	
	gsl_spline * rho_ur_spline;
	gsl_interp_accel * acc_rho_ur;

	gsl_spline * cs2_spline;
	gsl_interp_accel * acc_cs2;

	gsl_spline * cs2_prime_spline;
	gsl_interp_accel * acc_cs2_prime;

	gsl_spline * rho_smg_spline;
	gsl_interp_accel * acc_rho_smg;

	gsl_spline * rho_smg_prime_spline;
	gsl_interp_accel * acc_rho_smg_prime;

	gsl_spline * p_smg_spline;
	gsl_interp_accel * acc_p_smg;

	gsl_spline * p_smg_prime_spline;
	gsl_interp_accel * acc_p_smg_prime;

	gsl_spline * p_tot_spline;
	gsl_interp_accel * acc_p_tot;

	gsl_spline * p_tot_prime_spline;
	gsl_interp_accel * acc_p_tot_prime;

	gsl_spline * alpha_K_spline;
	gsl_interp_accel * acc_alpha_K;

	gsl_spline * alpha_K_prime_spline;
	gsl_interp_accel * acc_alpha_K_prime;

	gsl_spline * alpha_B_spline;
	gsl_interp_accel * acc_alpha_B;

	gsl_spline * alpha_B_prime_spline;
	gsl_interp_accel * acc_alpha_B_prime;

	gsl_spline * alpha_M_spline;
	gsl_interp_accel * acc_alpha_M;

	gsl_spline * alpha_T_spline;
	gsl_interp_accel * acc_alpha_T;

	gsl_spline * M_star_2_smg_spline;
	gsl_interp_accel * acc_M_star_2_smg;

	gsl_spline * D_M_star_2_smg_spline;
	gsl_interp_accel * acc_D_M_star_2_smg;

	gsl_spline * cs2num_spline;
	gsl_interp_accel * acc_cs2num;

	gsl_spline * kin_D_spline;
	gsl_interp_accel * acc_kin_D;

	gsl_spline * lambda_2_spline;
	gsl_interp_accel * acc_lambda_2;

	gsl_spline * tauspline;
	gsl_interp_accel * acc_tau;
#endif
	int num_ncdm;
};

#endif
