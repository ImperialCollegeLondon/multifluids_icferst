!    Copyright (C) 2020 Imperial College London and others.
!
!    This library is free software; you can redistribute it and/or
!    modify it under the terms of the GNU Affero General Public License
!    as published by the Free Software Foundation,
!    version 3.0 of the License.
!
!    This library is distributed in the hope that it will be useful,
!    but WITHOUT ANY WARRANTY; without seven the implied warranty of
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
!    Lesser General Public License for more details.
!
!    You should have received a copy of the GNU General Public
!    License along with this library; if not, write to the Free Software
!    Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307
!    USA
#include "fdebug.h"
!> This module contains all the tools to assemble and solve the equations and fields associated with the CV mesh, i.e.
!> transport equation, continuity equation, DCVFE gradient matrix and the Laplacian system for the zeta-potential
module cv_advection

    use fldebug

    use fields
    use solvers

    use reference_counting
    use memory_diagnostics

    use solvers_module
    use spud
    use global_parameters
    use futils, only: int2str
    use adapt_state_prescribed_module
    use sparse_tools
    use sparsity_patterns
    use surface_integrals, only :integrate_over_surface_element
    use petsc_tools
    use vtk_interfaces

    use shape_functions_Linear_Quadratic
    use shape_functions_NDim
    use shape_functions_prototype
    use matrix_operations
    use Copy_Outof_State
    use boundary_conditions

    use multi_interpolation
    use multi_tools
    use multi_data_types
    use multi_pipes
    use multiphase_EOS
#ifdef HAVE_PETSC_MODULES
  use petsc
#endif

    implicit none
    !>calculates derivatives of vector fields
    interface DG_DERIVS_ALL
        module procedure DG_DERIVS_ALL1
        module procedure DG_DERIVS_ALL2
    end interface DG_DERIVS_ALL

    !>Packs field together to be later on used for high order computations
    interface PACK_LOC_ALL
        module procedure PACK_LOC_ALL1
        module procedure PACK_LOC_ALL2
        module procedure PACK_LOC_ALL3
    end interface PACK_LOC_ALL

#include "petsc_legacy.h"

    INTEGER, PARAMETER :: WIC_T_BC_DIRICHLET = 1, WIC_T_BC_ROBIN = 2, &
        WIC_T_BC_DIRI_ADV_AND_ROBIN = 3, WIC_D_BC_DIRICHLET = 1, &
        WIC_U_BC_DIRICHLET = 1, &
        WIC_U_BC_ROBIN = 2, &
        WIC_U_BC_DIRI_ADV_AND_ROBIN = 3, &
        WIC_U_BC_DIRICHLET_INOUT = 2, &
        WIC_P_BC_DIRICHLET = 1, &
        WIC_P_BC_FREE = 2

    logical, save :: new_flux_as_old_after_adapt = .false.
    real, dimension(:,:,:), allocatable, save :: cty_face_side
    real, dimension(:), allocatable, save :: cty_mass_mn
    real, dimension(:,:), allocatable, save :: cty_deriv_store
    real, dimension(:,:), allocatable, save :: cty_residual_store
    logical, save :: cty_residual_valid = .false.
    logical, save :: cty_face_side_valid = .false.
    integer, save :: cty_face_side_nface = 0, cty_face_side_nphase = 0, cty_face_side_totele = -1, cty_face_side_nonods = -1
    real, save :: cty_face_side_xsum = 0.0, cty_face_side_csum = 0.0
    logical, save :: cty_den_frozen = .false.
    real, dimension(:,:), allocatable, save :: cty_den_store

contains

    !---------------------------------------------------------------------------
    !> @author Chris Pain, Pablo Salinas
    !> @brief This subroutines generates the transport equation for a cv field. It also can generate the Continuity equation if GETCT = .true.
    !> and also generate the gradient matrix of the momentum equation for the DCVFE method if the option is activated
    !>
    !>@param  state   Linked list containing all the fields defined in diamond and considered by Fluidity
    !>@param  packed_state  Linked list containing all the fields used by IC-FERST, memory partially shared with state
    !>@param  final_phase This is the final phase to be assembled, in this way we can assemble from phase 1 to final_phase not necessarily being for all the phases
    !>@param Mdims Data type storing all the dimensions describing the mesh, fields, nodes, etc
    !>@param  CV_GIdims Gauss integration numbers for CV fields
    !>@param  FE_GIdims Gauss integration numbers for FE fields
    !>@param  CV_funs Shape functions for the CV mesh
    !>@param  FE_funs Shape functions for the FE mesh
    !>@param  Mspars Sparsity of the matrices
    !>@param  ndgln Global to local variables
    !>@param  Mdisopt Discretisation options
    !>@param  Mmat Matrices for ICFERST
    !>@param  upwnd Sigmas to compute the fluxes at the interphase for porous media
    !>@param  tracer  Tracer considered for the transport equation
    !>@param  density  Density of the field
    !>@param  velocity  Velocity of the field
    !>@param  multi_absorp  Absoprtion of associated with the transport field
    !>@param  CV_DISOPT, CV_DG_VEL_INT_OPT, IGOT_THETA_FLUX. More Discretisation options
    !>@param  IGOT_T2. True (1) if solving for a tracer, false otherwise
    !>@param  DIAG_SCALE_PRES Diagonal scaling of (distributed) pressure matrix (used to treat pressure implicitly)
    !>@param  DIAG_SCALE_PRES_COUP  Diagonal scaling of (distributed) pressure matrix (for wells)
    !>@param  INV_B   Coupling term of the wells
    !>@param  MASS_MN_PRES ??
    !>@param  MASS_SUF ??
    !>@param  DEN_ALL  Density of the field, different memory to the input field density, used to apply the Boussinesq approximation
    !>@param  DENOLD_ALL  Density of the field, different memory to the input field density, used to apply the Boussinesq approximation
    !>@param  THETA_GDIFF ! (nphase,Mdims%cv_nonods)
    !>@param  THETA_FLUX, ONE_M_THETA_FLUX, THETA_FLUX_J, ONE_M_THETA_FLUX_J
    !>@param  DT, CV_THETA, CV_BETA: Time step size and discretisation options
    !>@param  SUF_SIG_DIAGTEN_BC. Like upwnd but for the boundary
    !>@param  DERIV   Derivative of the density against the pressure (nphase,Mdims%cv_nonods)
    !>@param  CV_P ! Control volume pressure, useless for the DCVFEM (1,Mdims%npres,Mdims%cv_nonods)
    !>@param  SOURCT_ALL  Source term of the tracer equation
    !>@param  ABSORBT_ALL Absorption to be used here
    !>@param  VOLFRA_PORE   Porosity field (Mdims%npres,Mdims%totele)
    !>@param  GETCV_DISC  obtain the transport equation
    !>@param GETCT obtain the continuity equation
    !>@param GET_THETA_FLUX, USE_THETA_FLUX,  got_free_surf???
    !>@param THERMAL true if solving for heat transport
    !>@param  MEAN_PORE_CV   Porosity defined control volume wise
    !>@param  MASS_ELE_TRANSP Mass of the elements
    !>@param  saturation PhaseVolumeFraction field
    !>@param  TDIFFUSION  Diffusion associated with the tracer field
    !>@param  Phase_with_Pc   Field that defines the capillary pressure, i.e. non-wetting phase
    !>@param  VAD_parameter  Vanishing artificial diffusion parameter
    !>@param  Courant_number  Obvious ins't it?
    !>@param  Permeability_tensor_field  Permeability field
    !>@param  calculate_mass_delta  Variable used to control the mass conservation of the system
    !>@param  eles_with_pipe  Elements that have a pipe
    !>@param  pipes_aux  Information required to define wells
    !>@param  porous_heat_coef, porous_heat_coef_old includes an average of porous and fluid heat coefficients
    !>@param  solving_compositional Solving for composition if true
    !>@param assemble_collapsed_to_one_phase Collapses phases and solves for one single temperature. When there is thermal equilibrium
    !>@param  outfluxes  Contains all the fields required to compute the outfluxes of the model and create the outfluxes.csv file. Computed when assembling the continuity equation
    !>@param  nonlinear_iteration Current non-linear iteration
  !---------------------------------------------------------------------------
    SUBROUTINE CV_ASSEMB( state, packed_state, &
          final_phase, Mdims, CV_GIdims, CV_funs, Mspars, ndgln, Mdisopt, Mmat, upwnd, &
          tracer, velocity, density, &
          DIAG_SCALE_PRES, DIAG_SCALE_PRES_COUP, INV_B,&
          DEN_ALL, DENOLD_ALL, &
          CV_DISOPT, CV_DG_VEL_INT_OPT, DT, CV_THETA, CV_BETA, &
          SUF_SIG_DIAGTEN_BC, &
          DERIV, CV_P, &
          SOURCT_ALL, ABSORBT_ALL, VOLFRA_PORE, VOLFRA_PORE_TOTAL, &
          GETCV_DISC, GETCT, &
          IGOT_T2, IGOT_THETA_FLUX, GET_THETA_FLUX, USE_THETA_FLUX, &
          THETA_FLUX, ONE_M_THETA_FLUX, THETA_FLUX_J, ONE_M_THETA_FLUX_J, THETA_GDIFF, &
          MEAN_PORE_CV, MEAN_PORE_CV_TOTAL, &
          MASS_MN_PRES, THERMAL, &
          got_free_surf,  MASS_SUF, &
          MASS_ELE_TRANSP, &
          TDIFFUSION, &
          saturation, VAD_parameter, Phase_with_Pc, Courant_number,&
          Permeability_tensor_field, calculate_mass_delta, eles_with_pipe, pipes_aux, &
          porous_heat_coef,porous_heat_coef_old, outfluxes, solving_compositional, nonlinear_iteration,&
          assemble_collapsed_to_one_phase)
          !  =====================================================================
          !     In this subroutine the advection terms in the advection-diffusion
          !     equation (in the matrix and RHS) are calculated as ACV and CV_RHS.
          !
          !     This routine uses a Control Volume (CV) formulation to compute
          !     the advection terms. The general procedure is as follows:
          !
          !        1. For each node-pair, define which node is the donor, which is
          !           the receptor and define an "upwind" value of the field being
          !           advected (and the accompanying "density"; see note below)
          !        2. Calculate the volume flux across the CV face that separates
          !           these two nodes
          !        3. Estimate the value of the advected variable at the control
          !           volume face.
          !        4. Using information from the donor, receptor and upwind nodes,
          !           limit the field face value (removes oscillations from the
          !           solution)
          !        5. Assemble the fluxes to form the matrix and rhs of the
          !           advection equation
          !
          !     This procedure is implemented by considering the CV to be made up
          !     of a number of sub-control-volumes, which represent the part of
          !     the control volume within a given element.  The assembly of terms
          !     considers each of these sub-CVs in turn, calculating (and limiting)
          !     the flux across sub-CV faces that are external to the CV...
          !
          !     NOTE: Add in note about what density is in this sub!!!
          !
          !     To define the "upwind" value of the field variable, which is
          !     necessary for the limiting scheme, either:
          !
          !        A. The upwind value of the field variable to be advected is
          !           found by interpolation and stored in a matrix (TUPWIND)
          !        B. The neighbouring nodes are searched for the local maximum
          !           and minimum
          !
          !     The subroutine has several options...
          !
          !     Discretisation option
          !     ---------------------
          !      - The estimate of the face value may be determined in one of
          !        several ways.
          !      - The face value may be centered in time by either a specified
          !        CV_THETA value, or a non-linear CV_THETA value that is determined
          !        automatically.
          !      - The face value may be limited using a univeral-limiter-type
          !        scheme, or a limited-downwind scheme that is ideal for INTERFACE
          !        TRACKING.  Alternatively no limiting can be applied.
          !
          !     These options are defined by the value of CV_DISOPT, which corresponds
          !     to the clast digit of the GEM option NDISOT for the field in question.
          !
          !     CV_DISOPT=discretisation option in space and time
          !     ------------------------------------------------------------------
          !     CV_DISOPT   Method for face-value est.    Time-stepping     Limiting
          !     ------------------------------------------------------------------
          !       =0      1st order in space          Theta=specified    UNIVERSAL
          !       =1      1st order in space          Theta=non-linear   UNIVERSAL
          !       =2      Trapezoidal rule in space   Theta=specified    UNIVERSAL
          !       =2 if isotropic limiter then FEM-quadratic & stratification adjust. Theta=non-linear
          !       =3      Trapezoidal rule in space   Theta=non-linear   UNIVERSAL
          !       =4      Finite elements in space    Theta=specified    UNIVERSAL
          !       =5      Finite elements in space    Theta=non-linear   UNIVERSAL
          !       =6      Finite elements in space    Theta=specified    NONE
          !       =7      Finite elements in space    =non-linear   NONE
          !       =8      Finite elements in space    Theta=specified    DOWNWIND+
          !       =9      Finite elements in space    Theta=non-linear   DOWNWIND+
          !
          !     CV_DG_VEL_INT_OPT=interface velocity calculation option between elements
          !
          !     Limiting scheme
          !     ---------------
          !     The limiting scheme is defined in the subroutine NVDFUNNEW;
          !     the limited values are computed in subroutine ANONVDLIM/ONVDLIM.
          !
          !     ONVDLIM is the original limiting algorithm
          !
          !     ANONVDLIM is a new anisoptropic limiting algorithm, which is
          !     called if either ALOLIM=1 (where ALOLIM is an option flag set
          !     in this subroutine), or if the interface tracking limiting option
          !     is selected (CV_DISOPT=8/9).  ***In general ALOLIM appears to be set to 1 (GSC)
          !
          !     NOTE: ANONVDLIM only works for TETS; for all other element types
          !     ONVDLIM is used.
          !
          !
          !     IMPORTANT INPUTS:
          !     ----------------
          !
          !     CSR_ACV   - Matrix for assembling the advection terms (empty on input)
          !     CV_RHS      - Right-hand side vector for advection-diffusion terms
          !     X,Y,Z    - Node co-ordinates
          !     NU       - Nodal velocity component
          !     T,TOLD   - New and old advected field values at nodes
          !     DEN,  - New and old "density" at nodes, which is actually a constant
          !     DENOLD     multiplying the advection diffusion equation for the field
          !     CV_DISOPT   - The discretisation/limiting option (see above)
          !     DT       - The time step
          !     CV_THETA    - The time-stepping discretisation parameter
          !     CV_BETA     - Conservative(1.)/non-conservative(0.) flag
          !     ELE_TYP   - Integer flag definining element type
          !
          !     IMPORTANT OUTPUTS:
          !     -----------------
          !
          !     CSR_ACV   - Matrix updated to include the advection terms
          !     CV_RHS      - Right-hand side vector updated to include advection terms
          !
          !
          !     IMPORTANT LOCAL PARAMETERS:
          !     --------------------------
          !
          !     TIMOPT    - Temporal discretisation option, derived from CV_DISOPT.
          !                (1 for non-linear theta; 0 for theta specified (THETA))
          !
          !
          !***********************************************************************
          ! Inputs/Outputs
          IMPLICIT NONE
          type( state_type ), dimension( : ), intent( inout ) :: state
          type( state_type ), intent( inout ) :: packed_state
          integer, intent(in) ::  final_phase
          type(multi_dimensions), intent(in) :: Mdims
          type(multi_GI_dimensions), intent(in) :: CV_GIdims
          type(multi_GI_dimensions) :: FE_GIdims
          type(multi_shape_funs), intent(inout) :: CV_funs
          type(multi_shape_funs) :: FE_funs
          type(multi_sparsities), intent(in) :: Mspars
          type(multi_ndgln), intent(in) :: ndgln
          type (multi_discretization_opts) :: Mdisopt
          type (multi_matrices), intent(inout) :: Mmat
          type (porous_adv_coefs), intent(inout) :: upwnd
          type(tensor_field), intent(inout), target :: tracer
          type(tensor_field), intent(in), target :: density
          type(tensor_field), intent(in) :: velocity
          INTEGER, intent( in ) :: CV_DISOPT, CV_DG_VEL_INT_OPT, &
              IGOT_T2, IGOT_THETA_FLUX
          REAL, DIMENSION( :, : ), intent( inout ), allocatable :: DIAG_SCALE_PRES
          REAL, DIMENSION( :, :, : ), intent( inout ), allocatable :: DIAG_SCALE_PRES_COUP
          REAL, DIMENSION( :, :, : ), intent( inout ), allocatable :: INV_B
          REAL, DIMENSION( : ), intent( inout ) :: MASS_MN_PRES
          REAL, DIMENSION( : ), intent( inout ) :: MASS_SUF
          REAL, DIMENSION( :, : ), target, intent( inout ) :: DEN_ALL
          REAL, DIMENSION( :, : ), intent( inout ) :: DENOLD_ALL
          REAL, DIMENSION( :, : ), intent( inout ) :: THETA_GDIFF ! (nphase,Mdims%cv_nonods)
          REAL, DIMENSION( :, : ), intent( inout ), optional :: THETA_FLUX, ONE_M_THETA_FLUX, THETA_FLUX_J, ONE_M_THETA_FLUX_J
          REAL, intent( in ) :: DT, CV_THETA, CV_BETA
          REAL, DIMENSION( :, : ), intent( in ) :: SUF_SIG_DIAGTEN_BC
          REAL, DIMENSION( :, : ), intent( in ) :: DERIV
          REAL, DIMENSION( :, :, : ), intent( in ) :: CV_P ! (1,Mdims%npres,Mdims%cv_nonods)
          REAL, DIMENSION( :, : ), intent( in) :: SOURCT_ALL
          REAL, DIMENSION( :, :, : ), pointer, intent( in ) :: ABSORBT_ALL
          REAL, DIMENSION( :, : ), intent( in ) :: VOLFRA_PORE, VOLFRA_PORE_TOTAL
          LOGICAL, intent( in ) :: GETCV_DISC, GETCT, GET_THETA_FLUX, USE_THETA_FLUX, THERMAL, got_free_surf
          ! got_free_surf - INDICATED IF WE HAVE A FREE SURFACE - TAKEN FROM DIAMOND EVENTUALLY...
          REAL, DIMENSION( :, : ), intent( inout ) :: MEAN_PORE_CV, MEAN_PORE_CV_TOTAL
          REAL, DIMENSION( : ), intent( inout ), OPTIONAL  :: MASS_ELE_TRANSP
          type(tensor_field), intent(in), optional, target :: saturation
          REAL, DIMENSION( :, :, :, : ), intent( in ), optional :: TDIFFUSION
          !Variables for Vanishing artificial diffusion
          integer, optional, intent(in) :: Phase_with_Pc
          real, optional, dimension(:), intent(in) :: VAD_parameter
          !Variables to cache get_int_vel OLD
          real, optional, dimension(:), intent(inout) :: Courant_number
          type( tensor_field ), optional, pointer, intent(in) :: Permeability_tensor_field
          logical :: have_porosity_total = .false.
          logical, save :: have_been_read = .false.
          ! Calculate_mass variable
          real, dimension(:,:), optional :: calculate_mass_delta
          type(pipe_coords), dimension(:), optional, intent(in):: eles_with_pipe
          type (multi_pipe_package), intent(in) :: pipes_aux
          REAL, DIMENSION( :), optional, intent(in) :: porous_heat_coef, porous_heat_coef_old
          logical, optional, intent(in) :: solving_compositional, assemble_collapsed_to_one_phase
          ! Variable to store outfluxes
          type (multi_outfluxes), optional, intent(inout) :: outfluxes
          !Non-linear iteration count
          integer, optional, intent(in) :: nonlinear_iteration
          ! ###################Local variables############################
          REAL :: ZERO_OR_TWO_THIRDS

          REAL, dimension(:,:), ALLOCATABLE :: FXGI_ALL, int_UDGI_ALL, A_STAR_X_ALL,VEC_VEL2
          REAL, dimension(:), ALLOCATABLE :: courant_or_minus_one_new, int_XI_LIMIT,&
              P_STAR, U_DOT_GRADF_GI, A_STAR_F, RESIDGI, ELE_LENGTH_SCALE,FEMFGI, RGRAY, DIFF_COEF, COEF,&
              RSCALE, COEF2, FEMFGI_CENT, FEMFGI_UP, UBCZERO

          !        ===>  LOGICALS  <===
          ! if integrate_other_side then just integrate over a face when cv_nodj>cv_nodi
          logical, PARAMETER :: integrate_other_side= .true.
          ! if .not.correct_method_petrov_method then we can compare our results directly with previous code...
          logical, PARAMETER :: correct_method_petrov_method= .true.
          LOGICAL :: GETMAT, D1, D3, GOT_DIFFUS, INTEGRAT_AT_GI, GET_GTHETA, QUAD_OVER_WHOLE_ELE
          logical :: skip, GOT_T2, use_volume_frac_T2, FEM_continuity_equation, logical_igot_theta_flux, zero_vel_BC
          ! THETA_VEL_HAT=0.0 does not change NDOTQOLD, THETA_VEL_HAT=1.0 sets NDOTQOLD=NDOTQNEW.
          ! If THETA_VEL_HAT<0.0 then automatically choose THETA_VEL to be as close to THETA_VEL_HAT (e.g.=0) as possible.
          ! This determins how implicit velocity is in the cty eqn. (from fully implciit =1.0, to do not alter the scheme =0.)
          ! Zhi try THETA_VEL_HAT = 1.0
          real :: THETA_VEL_HAT = 1.0
          ! if APPLY_ENO then apply ENO method to T and TOLD
          LOGICAL :: APPLY_ENO
          ! If GET_C_IN_CV_ADVDIF_AND_CALC_C_CV then form the Mmat%C matrix in here also based on control-volume pressure.
          ! if RECAL_C_CV_RHS, calculate the RHS for the Mmat%C_CV matrix
          logical :: GET_C_IN_CV_ADVDIF_AND_CALC_C_CV
          LOGICAL :: DISTCONTINUOUS_METHOD, QUAD_ELEMENTS, use_reflect
          !Logical to check if we using a conservative method or not, to save cpu time
          logical :: conservative_advection
          logical :: cfs_store, cfs_reuse
          logical :: cfs_den
          logical :: cfs_rc
          real :: cfs_val
          real, dimension( :, : ), allocatable :: cfs_den_save, cfs_den_star
          type( tensor_field ), pointer :: cfs_pold
          integer :: cfs_j, cfs_count
          real :: cfs_dp
          logical :: cfs_mesh_same
          integer :: cfs_i, cfs_ngp
          real :: cfs_xsum, cfs_csum
          logical :: cfs_th
          real, dimension( Mdims%nphase ) :: cfs_cpc, cfs_cpf, cfs_cpfo
          real, dimension( :, : ), allocatable :: cfs_cpn, cfs_cpo
          logical :: cfs_th_const, cfs_const
          logical :: cfs_den_ok
          real, dimension( :, : ), allocatable :: cfs_denold_save
          type( scalar_field ), pointer :: cfs_cpfield
          integer :: cfs_stat
          ! GRAVTY is used in the free surface method only...
          !        ===> GENEREIC INTEGERS <===
          INTEGER :: COUNT, ELE, ELE2, GI, GCOUNT, SELE, U_KLOC, CV_ILOC, CV_JLOC, IPHASE, JPHASE, &
              CV_NODJ, CV_NODI, U_NODK, TIMOPT, X_NODI,  X_NODJ, CV_INOD = 0, MAT_NODI,  MAT_NODJ, FACE_ITS, NFACE_ITS, CV_SILOC
          INTEGER :: I, ELE3, k, NFIELD, CV_KLOC, CV_NODK, IFI, COUNT_IN = 0, COUNT_OUT = 0,CV_KLOC2,CV_NODK2,CV_SKLOC,&
              IPT_IN, IPT_OUT, U_KLOC2,U_NODK2,U_SKLOC, IPT,ILOOP,IMID,JMID, IGETCT, global_face, FEM_IT, nb, i_use_volume_frac_t2
          INTEGER, dimension(1) :: IDUM
          integer, dimension(:), pointer :: neighbours
          INTEGER, dimension(final_phase) :: LOC_WIC_T_BC_ALL
          !        ===>  GENERIC REALS  <===
          REAL :: HDC, RSUM, THERM_FTHETA, W_SUM_ONE1, W_SUM_ONE2, one_m_cv_beta, auxR
          REAL, dimension(final_phase) :: FTHETA, FTHETA_T2, ONE_M_FTHETA_T2OLD, FTHETA_T2_J, ONE_M_FTHETA_T2OLD_J, &
              ROBIN1, ROBIN2, BCZERO
          !Local copy of tracers and densities
          real, dimension(final_phase) :: LOC_T_J, LOC_TOLD_J, LOC_T_I, LOC_TOLD_I, LOC_DEN_J, LOC_DENOLD_J, LOC_DEN_I, LOC_DENOLD_I, &
              LOC_T2_J, LOC_T2OLD_J, LOC_T2_I, LOC_T2OLD_I, AUX_T, AUX2_T
          REAL :: GRAVTY
          character( len = option_path_len ) :: option_path2
          LOGICAL, DIMENSION( Mdims%x_nonods ) :: X_SHARE
          integer, dimension (Mdims%cv_nloc) ::CV_OTHER_LOC, SHAPE_CV_SNL
          integer, dimension (Mdims%cv_snloc) :: CV_SLOC2LOC
          integer, dimension (Mdims%u_nloc) ::U_OTHER_LOC
          integer, dimension (Mdims%u_snloc) :: U_SLOC2LOC
          integer, dimension (Mdims%mat_nloc) ::MAT_OTHER_LOC
          !Allocate only for get_CT
          INTEGER, DIMENSION( : ), allocatable :: &
              JCOUNT_KLOC, JCOUNT_KLOC2, ICOUNT_KLOC, ICOUNT_KLOC2, &
              C_JCOUNT_KLOC, C_JCOUNT_KLOC2, C_ICOUNT_KLOC, C_ICOUNT_KLOC2

          real, dimension (Mdims%cv_nonods) ::  SUM_CV
          real, dimension (:), pointer :: MASS_ELE
          type(vector_field), pointer :: vfield
          REAL, DIMENSION( Mdims%ndim, CV_GIdims%scvngi ) :: CVNORMX_ALL
          REAL, DIMENSION( :,: ), pointer :: XC_CV_ALL
          REAL, DIMENSION( Mdims%ndim,final_phase,Mdims%u_nloc ) :: UGI_COEF_ELE_ALL, UGI_COEF_ELE2_ALL
          REAL, DIMENSION( :, : ), allocatable :: CAP_DIFFUSION
          !###Variables for shape function calculation###
          type (multi_dev_shape_funs) :: SdevFuns
          type (multi_dev_shape_funs) :: FSdevFuns

          ! Variables used to calculate CV face values and depend on NFIELD:
          REAL, DIMENSION( :, : ), allocatable :: LOC_F, LOC_FEMF
          REAL, DIMENSION( :, : ), allocatable :: SLOC_F, SLOC_FEMF, SLOC2_F, SLOC2_FEMF
          REAL, DIMENSION( :, :, : ), allocatable :: LOC_UF
          INTEGER, DIMENSION( : ), allocatable :: SELE_LOC_WIC_F_BC
          REAL, DIMENSION( :, : ), allocatable :: SLOC_SUF_F_BC
          REAL, DIMENSION( : ), allocatable :: FUPWIND_IN, FUPWIND_OUT, LIMF, F_INCOME, F_NDOTQ
          ! Variables used in GET_INT_VEL_NEW:
          REAL, DIMENSION ( Mdims%ndim, final_phase, Mdims%u_nloc ) :: LOC_U, LOC2_U, LOC_NU, LOC2_NU, LOC_NUOLD, LOC2_NUOLD
          REAL, DIMENSION ( Mdims%ndim, final_phase, Mdims%u_snloc ) :: SLOC_NU, SLOC_NUOLD
          INTEGER :: CV_KNOD2, U_SNODK
          REAL, DIMENSION ( final_phase, Mdims%cv_nloc ) :: LOC_FEMT, LOC2_FEMT, LOC_FEMTOLD, LOC2_FEMTOLD, LOC_FEMT2, LOC2_FEMT2, &
                                                              LOC_FEMT2OLD, LOC2_FEMT2OLD
          ! nphase Variables:
          real, dimension(final_phase) :: NDOTQ
          real, dimension(final_phase) :: INCOME
          real, dimension(final_phase) :: CAP_DIFF_COEF_DIVDX
          real, dimension(final_phase) :: DIFF_COEF_DIVDX
          real, dimension(final_phase) :: DIFF_COEFOLD_DIVDX
          real, dimension(final_phase) :: NDOTQNEW
          real, dimension(final_phase) :: LIMDTOLD
          real, dimension(final_phase) :: INCOMEOLD
          real, dimension(final_phase) :: NDOTQOLD
          real, dimension(final_phase) :: LIMTOLD
          real, dimension(final_phase) :: LIMT
          real, dimension(final_phase) :: LIMT_HAT
          real, dimension(final_phase) :: LIMDOLD
          real, dimension(final_phase) :: FVT
          real, dimension(final_phase) :: LIMD
          real, dimension(final_phase) :: LIMDT
          real, dimension(final_phase)::LIMT2, LIMT2OLD
          real, dimension(final_phase, Mdims%cv_nonods) :: FEMT_ALL, FEMTOLD_ALL, FEMT2_ALL, FEMT2OLD_ALL, FEMDEN_ALL, FEMDENOLD_ALL
          REAL, DIMENSION( Mdims%ndim, final_phase, Mdims%cv_nloc, Mdims%totele ) :: DTX_ELE_ALL, DTOLDX_ELE_ALL
          REAL , DIMENSION( Mdims%ndim, final_phase ) :: NUGI_ALL, NUOLDGI_ALL
          real, dimension(final_phase, Mspars%small_acv%ncol) :: TUPWIND_MAT_ALL, TOLDUPWIND_MAT_ALL, DENUPWIND_MAT_ALL, &
              DENOLDUPWIND_MAT_ALL
          real, dimension(:,:), allocatable :: T2UPWIND_MAT_ALL, T2OLDUPWIND_MAT_ALL
          LOGICAL :: STORE, integrate_other_side_and_not_boundary
          REAL , DIMENSION( : ), ALLOCATABLE :: F_CV_NODJ, F_CV_NODI
          LOGICAL, DIMENSION( : ), ALLOCATABLE :: DOWNWIND_EXTRAP_INDIVIDUAL
          LOGICAL, DIMENSION( final_phase, max(igot_t2*6,4) ) :: IGOT_T_PACK, IGOT_T_CONST!variables for get_int_tden! Set up the fields...
          REAL, DIMENSION(  final_phase, max(igot_t2*6,4) ) :: IGOT_T_CONST_VALUE!variables for get_int_tden! Set up the fields...
          !Working variables
          real, dimension(:,:), pointer :: T_ALL, TOLD_ALL, T2_ALL, T2OLD_ALL, X_ALL
          real, dimension(:, :, :), pointer :: U_ALL, NU_ALL, NUOLD_ALL

          real, dimension( final_phase ) :: DIAG_SCALE_PRES_phase
          real, dimension( final_phase ) :: ct_rhs_phase_cv_nodi, ct_rhs_phase_cv_nodj
          real, dimension(Mdims%npres) :: R_PRES
          real, dimension( final_phase ) :: R_PHASE, R_PHASE_TOTAL, ct_rhs_phase

          !! boundary_condition fields
          type(tensor_field) :: velocity_BCs,tracer_BCs, density_BCs, saturation_BCs
          type(tensor_field) :: pressure_BCs
          type(tensor_field) :: tracer_BCs_robin2, saturation_BCs_robin2
          INTEGER, DIMENSION( 1 , Mdims%nphase , surface_element_count(tracer) ) :: WIC_T_BC_ALL, WIC_D_BC_ALL, WIC_T2_BC_ALL
          INTEGER, DIMENSION( Mdims%ndim , Mdims%nphase , surface_element_count(tracer) ) :: WIC_U_BC_ALL
          type( tensor_field ), pointer ::  pressure
          INTEGER, DIMENSION ( 1,Mdims%npres,surface_element_count(tracer) ) :: WIC_P_BC_ALL
          REAL, DIMENSION( :,:,: ), pointer :: SUF_T_BC_ALL,&
              SUF_T_BC_ROB1_ALL, SUF_T_BC_ROB2_ALL
          REAL, DIMENSION(:,:,: ), pointer :: SUF_D_BC_ALL,&
              SUF_T2_BC_ALL, SUF_T2_BC_ROB1_ALL, SUF_T2_BC_ROB2_ALL
          REAL, DIMENSION(:,:,: ), pointer :: SUF_U_BC_ALL
          REAL, DIMENSION( :,:,: ), allocatable, target :: SUF_T_BC,&
              SUF_T_BC_ROB1, SUF_T_BC_ROB2
          !Working variables for subroutines that are called several times
          real, dimension( Mdims%ndim,final_phase ) :: rdum_ndim_nphase_1
          real, dimension( final_phase ) :: rdum_nphase_1, rdum_nphase_2, rdum_nphase_3
          real, dimension( final_phase ) :: THETA_VEL
          real, dimension( final_phase) :: LOC_CV_RHS_I, LOC_CV_RHS_J, LOC_MAT_II, LOC_MAT_JJ, LOC_MAT_IJ, LOC_MAT_JI
          real :: bc_den, bc_denold
          logical :: clamp_pipe_theta, pipe_face, vad_pipe_gate
          logical :: post_adapt_new_flux
          logical :: upwind_face_values
          REAL, DIMENSION( final_phase ) :: FEMTGI_IPHA, NDOTQ_TILDE, NDOTQ_INT, DT_J, abs_tilde, NDOTQ2, DT_I, LIMT3
          REAL, DIMENSION ( Mdims%ndim,final_phase ) :: UDGI_ALL, UDGI2_ALL, UDGI_INT_ALL, ROW_SUM_INV_VI, ROW_SUM_INV_VJ, UDGI_ALL_FOR_INV
          type( vector_field ), pointer :: MeanPoreCV, MeanPoreCV_total
          real, dimension(:), allocatable :: DENOIN, CTILIN, DENOOU, CTILOU, FTILIN, FTILOU
          real, dimension(final_phase) :: DENOIN_B, CTILIN_B, DENOOU_B, CTILOU_B, FTILIN_B, FTILOU_B
          real :: VOL_FRA_FLUID_I, VOL_FRA_FLUID_J
          type( tensor_field_pointer ), dimension(4+2*IGOT_T2) :: psi,fempsi
          type( vector_field_pointer ), dimension(1) :: PSI_AVE,PSI_INT
          type( tensor_field ), pointer :: old_tracer, old_density, old_saturation, tfield!, temp_field, concentration_field
          type (tensor_field_pointer), allocatable, DIMENSION(:) :: outfluxes_fields

          ! variables for pipes (that are needed in cv_assemb as well), allocatable because they are big and barely used
          Real, dimension(:), pointer :: MASS_CV
          !Permeability and immobile fractions
          type( tensor_field ), pointer :: perm
          real, dimension( : , : ), pointer ::Imble_frac
          !Variables for Vanishing artificial diffusion (VAD)
          logical :: VAD_activated, between_elements, on_domain_boundary, flux_limited_vad
          !Variable to decide if we are introducing the sum of phases = 1 in Ct or elsewhere
          logical :: Solve_all_phases
          !Variables for get_int_vel_porous_vel
          logical :: permeability_jump
          real, dimension(Mdims%ndim, Mdims%ndim) :: inv_harmonic_perm
          real, dimension(final_phase):: rsum_nodi, rsum_nodj
          integer :: COUNT_SUF, P_JLOC, P_JNOD, stat, ipres
          REAL :: MM_GRAVTY
          !Variables for assemble_collapsed_to_one_phase; Note that diffusion parameters etc need
          logical :: loc_assemble_collapsed_to_one_phase !to be then scaled before getting into this subroutine
          integer :: assembly_phase
          !Variable to decide, for porous media, whether to use high order methods or not
          logical :: use_porous_limiter = .true.
          logical :: activate_limiters = .true.

          logical :: have_absorption
          !Variables for get int_vel_porous_vel
          REAL, DIMENSION( final_phase ) :: HF, HFOLD, GF, PINVTH, QINVTH
          logical :: iv_Incomming_flow
          REAL, DIMENSION(Mdims%ndim) :: iv_SUF_SIG_DIAGTEN_BC_GI
          INTEGER :: iv_u_kloc, iv_u_skloc, iv_cv_kloc, iv_idim, iv_CV_SKLOC, iv_CV_SNODK, iv_CV_SNODK_IPHA, iv_IPHASE, iv_u_kloc2
          real, dimension(final_phase) :: iv_aux_tensor, iv_sigma_aver, iv_aux_tensor2
          ! real, dimension(Mdims%ndim, Mdims%ndim) :: iv_ones
          ! ####Variables for outfluxes#####
          logical :: compute_outfluxes
          real, dimension(:, :,:), allocatable :: bcs_outfluxes!the total mass entering the domain is captured by 'bcs_outfluxes'
          real, dimension(:, :,:), allocatable :: bcs_outfluxes_mass
          real, dimension(:, :,:), allocatable :: bcs_outfluxes_vol
          real, allocatable, dimension(:) :: calculate_mass_internal  ! internal changes in mass will be captured by 'calculate_mass_internal'
          !Variables to speed up diffusivity computations
          logical :: has_anisotropic_diffusivity

          real, pointer :: X_3(:)

          T2_ALL => null()
          T2OLD_ALL => null()
          LIMDOLD = 0.0
          !Decide if we are solving for nphases-1
          Solve_all_phases = .not. have_option("/numerical_methods/solve_nphases_minus_one")
          !Check vanishing artificial diffusion options
          VAD_activated = .false.
          if (present(VAD_parameter) .and. present(Phase_with_Pc)) then
              VAD_activated = Phase_with_Pc >0
          end if
          flux_limited_vad = have_option("/numerical_methods/flux_limited_vad")
          !Check whether to use limiters or not
          call get_option("/geometry/simulation_quality", option_path2, stat=stat)
          activate_limiters = .not. trim(option_path2) == "fast"
          if (have_option("/numerical_methods/disable_limiters")) activate_limiters = .false.
          upwind_face_values = .not. activate_limiters
          if ( CV_DISOPT / 2 == 0 .and. len_trim( tracer%name ) > 6 ) then
              if ( is_PassiveTracer_field( tracer%name(7:) ) ) upwind_face_values = .true.
          end if
          !this is true if the user is asking for high order advection scheme
          use_porous_limiter = (Mdisopt%in_ele_upwind /= 0)
          !When using VAD, we want to use initially upwinding to ensure monotonocity, as high-order methods may not do it that well
          !we only do this for the first non-linear iteration
          if (present(nonlinear_iteration) .and. VAD_activated) use_porous_limiter = use_porous_limiter .and. nonlinear_iteration > 1
          !For tracers and single phase, not required to use the limiter
           if (tracer%name /= "PackedPhaseVolumeFraction" .or. Mdims%n_in_pres <2 ) use_porous_limiter = .false.
           if (.not. activate_limiters) use_porous_limiter = .false.!It requires the limiters to work
          logical_igot_theta_flux = IGOT_THETA_FLUX == 1


          loc_assemble_collapsed_to_one_phase = .false.
          if (present_and_true(assemble_collapsed_to_one_phase)) then
            loc_assemble_collapsed_to_one_phase = .true.
          end if
          have_absorption = associated( absorbt_all )

          !Check pressure matrix based on Control Volumes
          !If we do not have an index where we have stored Mmat%C_CV, then we need to calculate it
          if (Mmat%CV_pressure) then
              GET_C_IN_CV_ADVDIF_AND_CALC_C_CV = .not.Mmat%stored !.true.
          else
              GET_C_IN_CV_ADVDIF_AND_CALC_C_CV = .false.
          end if
          FEM_continuity_equation = have_option( '/geometry/Advance_options/FE_Pressure/FEM_continuity_equation' )
          apply_eno = have_option( "/numerical_methods/use_ENO_scheme" )

          !THETA_VEL_HAT has to be zero for porous media flow
          if ( is_porous_media ) then
              THETA_VEL_HAT = 0.0
          else
              THETA_VEL_HAT = 1.0
          end if

          call get_option( "/physical_parameters/gravity/magnitude", gravty, stat )

          !#################SET WORKING VARIABLES#################

          call get_var_from_packed_state(packed_state,PressureCoordinate = X_ALL,&
             OldNonlinearVelocity = NUOLD_ALL, NonlinearVelocity = NU_ALL)
          if (.not. present_and_true(solving_compositional)) then
            if (is_porous_media)  call get_var_from_packed_state(packed_state, CV_Immobile_Fraction = Imble_frac)
          end if
          !For every Field_selector value but 3 (saturation) we need U_ALL to be NU_ALL
          U_ALL => NU_ALL

          old_tracer=>extract_tensor_field(packed_state,GetOldName(tracer))
          old_density=>extract_tensor_field(packed_state,GetOldName(density))
          if (present(saturation)) then
              old_saturation=>extract_tensor_field(packed_state,&
                  GetOldName(saturation))
          end if
          T_ALL =>tracer%val(1,:,:)
          TOLD_ALL =>old_tracer%val(1,:,:)
          !Initialise local t2
          LIMT2 =1.0; LIMT2OLD = 1.0
          if (tracer%name == "PackedPhaseVolumeFraction") call get_var_from_packed_state(packed_state,Velocity = U_ALL)
         !################## END OF SET VARIABLES ##################
          compute_outfluxes = present(calculate_mass_delta) .and. present(outfluxes) .and. GETCT
          if (compute_outfluxes) then
              ! Initialise the calculate_mass variables
              !Allocate array to pass to store mass going through the boundaries
              if (allocated( outfluxes%outlet_id )) then
                  allocate(bcs_outfluxes(Mdims%nphase, Mdims%cv_nonods, 0:size(outfluxes%outlet_id))); bcs_outfluxes= 0.!position zero is to store outfluxes over all bcs
                  allocate(bcs_outfluxes_mass(Mdims%nphase, Mdims%cv_nonods, 0:size(outfluxes%outlet_id))); bcs_outfluxes_mass= 0.!position zero is to store outfluxes over all bcs
                  allocate(bcs_outfluxes_vol(Mdims%nphase, Mdims%cv_nonods, 0:size(outfluxes%outlet_id))); bcs_outfluxes_vol= 0.!position zero is to store outfluxes over all bcs
                else
                  allocate(bcs_outfluxes(Mdims%nphase, Mdims%cv_nonods, 0:1)); bcs_outfluxes= 0.!position zero is to store outfluxes over all bcs
                  allocate(bcs_outfluxes_mass(Mdims%nphase, Mdims%cv_nonods, 0:1)); bcs_outfluxes_mass= 0.!position zero is to store outfluxes over all bcs
                  allocate(bcs_outfluxes_vol(Mdims%nphase, Mdims%cv_nonods, 0:1)); bcs_outfluxes_vol= 0.!position zero is to store outfluxes over all bcs
              end if
              allocate ( calculate_mass_internal(final_phase));calculate_mass_internal(:) = 0.0  ! calculate_internal_mass subroutine
              allocate(outfluxes_fields(size(outfluxes%field_names,2)))
              !Use this as flag to know whether we are outputting the csv file or not here
              if (allocated(outfluxes%area_outlet)) then
                !Initialize to zero the area of the outlet surfaces
                 outfluxes%area_outlet = 0.; outfluxes%totout = 0.
                !Quadrature weights of the outlet surfaces, stored so the surface averages can be evaluated at dump time from the current nodal values
                if (outfluxes%calculate_flux) then
                  if (allocated(outfluxes%avg_weights)) then
                    if (size(outfluxes%avg_weights,2) /= Mdims%cv_nonods) deallocate(outfluxes%avg_weights)
                  end if
                  if (.not. allocated(outfluxes%avg_weights)) &
                    allocate(outfluxes%avg_weights(Mdims%nphase, Mdims%cv_nonods, size(outfluxes%outlet_id)))
                  outfluxes%avg_weights = 0.
                end if
                !Extract fields to be used for the outfluxes section
                do k = 1, size(outfluxes%field_names,2)!We use the first phase as it is the one that must contain all the prognostic fields
                    outfluxes_fields(k)%ptr =>extract_tensor_field( packed_state, "Packed"//outfluxes%field_names(1,k) )
                    if (outfluxes%calculate_flux)outfluxes%avgout(k, :,:) = 0.0
                end do
              end if
          end if

          !! Get boundary conditions from field
          call get_entire_boundary_condition(tracer,['weakdirichlet','robin        '],tracer_BCs,WIC_T_BC_ALL,boundary_second_value=tracer_BCs_robin2)
          call get_entire_boundary_condition(density,['weakdirichlet'],density_BCs,WIC_D_BC_ALL)
          if (present(saturation))&
              call get_entire_boundary_condition(saturation,['weakdirichlet','robin        '],saturation_BCs,WIC_T2_BC_ALL,boundary_second_value=saturation_BCs_robin2)
          call get_entire_boundary_condition(velocity,['weakdirichlet'],velocity_BCs,WIC_U_BC_ALL)
          if(got_free_surf.or.is_porous_media .or. Mmat%CV_pressure) then
              pressure => EXTRACT_TENSOR_FIELD( PACKED_STATE, "PackedFEPressure" )
              call get_entire_boundary_condition(pressure,['weakdirichlet','freesurface  '],pressure_BCs,WIC_P_BC_ALL)
          endif

          !! reassignments to old arrays, to be discussed
          SUF_T_BC_ALL=>tracer_BCs%val
          SUF_T_BC_ROB1_ALL=>tracer_BCs%val ! re-using memory from dirichlet bc.s for Robin bc
          SUF_T_BC_ROB2_ALL=>tracer_BCs_robin2%val
          SUF_D_BC_ALL=>density_BCs%val
          SUF_U_BC_ALL=>velocity_BCs%val
          if(present(saturation)) then
              SUF_T2_BC_ALL=>saturation_BCs%val
              SUF_T2_BC_ROB1_ALL=>saturation_BCs%val ! re-using memory from dirichlet bc.s for Robin bc
              SUF_T2_BC_ROB2_ALL=>saturation_BCs_robin2%val
          end if

          IDUM = 0
          ewrite(3,*) 'In CV_ASSEMB'
          GOT_DIFFUS = .false.;
          if (present(TDIFFUSION)) then
              GOT_DIFFUS = ( R2NORM( TDIFFUSION, size(TDIFFUSION,1) * size(TDIFFUSION,2) * size(TDIFFUSION,3) * size(TDIFFUSION,4)  ) /= 0 )!<=I hate this thing...
              call allor(GOT_DIFFUS)                                                  !it should be if present then true, but it breaks the parallel CWC P1DGP2
          end if
          if (GOT_DIFFUS) has_anisotropic_diffusivity =  has_anisotropic_diffusion(tracer)
          call get_option( "/material_phase[0]/phase_properties/Viscosity/viscosity_scheme/zero_or_two_thirds", zero_or_two_thirds, default=2./3. )
          ewrite(3,*)'CV_DISOPT, CV_DG_VEL_INT_OPT, DT, CV_THETA, CV_BETA, GOT_DIFFUS:', &
              CV_DISOPT, CV_DG_VEL_INT_OPT, DT, CV_THETA, CV_BETA, GOT_DIFFUS
          ewrite(3,*)'GETCV_DISC, GETCT', GETCV_DISC, GETCT

          !cv_beta == 1 means conservative, meaning that everything multiplied by one_m_cv_beta can be ignored
          one_m_cv_beta = 1.0 - cv_beta
          conservative_advection = abs(one_m_cv_beta) <= RM8
          post_adapt_new_flux = new_flux_as_old_after_adapt .and. .not. GETCT .and. &
              .not. present_and_true(solving_compositional) .and. &
              .not. conservative_advection .and. trim(tracer%name) /= "PackedPhaseVolumeFraction"
          clamp_pipe_theta = Mdims%npres > 1
          vad_pipe_gate = clamp_pipe_theta .and. trim(tracer%name) /= "PackedPhaseVolumeFraction"
          cfs_xsum = 0.0; cfs_csum = 0.0; cfs_mesh_same = .false.
          if ( is_porous_media .and. Mdims%n_in_pres == 1 ) then
              cfs_xsum = sum( X_ALL )
              do cfs_i = 1, size( ndgln%cv )
                  cfs_csum = cfs_csum + real( ndgln%cv( cfs_i ) ) * real( cfs_i )
              end do
              cfs_mesh_same = cty_face_side_valid .and. ( cty_face_side_totele == Mdims%totele ) &
                  .and. ( cty_face_side_nonods == Mdims%cv_nonods ) .and. ( cty_face_side_xsum == cfs_xsum ) &
                  .and. ( cty_face_side_csum == cfs_csum )
          end if
          cfs_th = .false.; cfs_th_const = .false.; cfs_cpc = 1.0
          if ( THERMAL .and. is_porous_media .and. Mdims%n_in_pres == 1 .and. ( .not. GETCT ) .and. conservative_advection &
              .and. freeze_pressure_in_density .and. cty_face_side_valid .and. cty_den_frozen .and. ( .not. has_boussinesq_aprox ) &
              .and. ( .not. present_and_true( solving_compositional ) ) .and. trim( density%name ) == "PackedDensity" &
              .and. ( .not. have_option( "/porous_media/porous_properties/scalar_field::porosity_total" ) ) ) then
              cfs_th = ( size( DEN_ALL, 1 ) == Mdims%nphase ) .and. ( size( DENOLD_ALL, 1 ) == Mdims%nphase ) &
                  .and. ( size( DENOLD_ALL, 2 ) == size( DEN_ALL, 2 ) ) .and. ( size( old_density%val, 2 ) == Mdims%nphase ) &
                  .and. ( size( old_density%val, 3 ) == size( DEN_ALL, 2 ) ) .and. ( size( density%val, 2 ) == Mdims%nphase ) &
                  .and. ( size( density%val, 3 ) == size( DEN_ALL, 2 ) ) .and. ( size( state ) >= Mdims%nphase )
              cfs_th_const = cfs_th
              if ( cfs_th ) then
                  allocate( cfs_cpn( Mdims%nphase, size( DEN_ALL, 2 ) ), cfs_cpo( Mdims%nphase, size( DEN_ALL, 2 ) ) )
                  do cfs_i = 1, Mdims%nphase
                      cfs_const = .false.
                      cfs_cpfield => extract_scalar_field( state( cfs_i ), 'TemperatureHeatCapacity', cfs_stat )
                      if ( cfs_stat == 0 ) then
                          if ( size( cfs_cpfield%val ) >= 1 ) cfs_const = ( minval( cfs_cpfield%val ) == maxval( cfs_cpfield%val ) ) &
                              .and. ( cfs_cpfield%val( 1 ) > 0.0 )
                      end if
                      if ( cfs_const ) then
                          cfs_cpc( cfs_i ) = cfs_cpfield%val( 1 )
                          cfs_cpn( cfs_i, : ) = cfs_cpc( cfs_i ); cfs_cpo( cfs_i, : ) = cfs_cpc( cfs_i )
                      else
                          cfs_th_const = .false.
                          where ( density%val( 1, cfs_i, : ) > 0.0 )
                              cfs_cpn( cfs_i, : ) = DEN_ALL( cfs_i, : ) / density%val( 1, cfs_i, : )
                          elsewhere
                              cfs_cpn( cfs_i, : ) = -1.0
                          end where
                          where ( old_density%val( 1, cfs_i, : ) > 0.0 )
                              cfs_cpo( cfs_i, : ) = DENOLD_ALL( cfs_i, : ) / old_density%val( 1, cfs_i, : )
                          elsewhere
                              cfs_cpo( cfs_i, : ) = -1.0
                          end where
                      end if
                  end do
                  if ( any( cfs_cpn /= cfs_cpn ) .or. any( cfs_cpo /= cfs_cpo ) .or. minval( cfs_cpn ) <= 0.0 &
                      .or. minval( cfs_cpo ) <= 0.0 .or. maxval( cfs_cpn ) > huge( 1.0 ) .or. maxval( cfs_cpo ) > huge( 1.0 ) ) then
                      cfs_th = .false.
                  end if
              end if
              if ( .not. cfs_th ) then
                  cfs_cpc = 1.0; cfs_th_const = .false.
                  if ( allocated( cfs_cpn ) ) deallocate( cfs_cpn )
                  if ( allocated( cfs_cpo ) ) deallocate( cfs_cpo )
              end if
          end if
          cfs_den = .false.
          if ( is_porous_media .and. Mdims%n_in_pres == 1 .and. ( .not. GETCT ) .and. conservative_advection &
              .and. freeze_pressure_in_density .and. ( ( .not. THERMAL ) .or. cfs_th ) .and. cty_face_side_valid .and. cty_den_frozen &
              .and. trim( tracer%name ) /= "PackedPhaseVolumeFraction" .and. ( .not. present_and_true( solving_compositional ) ) ) then
              if ( cfs_mesh_same .and. allocated( DEN_PFROZEN ) .and. allocated( cty_mass_mn ) .and. allocated( cty_deriv_store ) ) then
                  cfs_den = ( size( DEN_PFROZEN, 1 ) == size( DEN_ALL, 1 ) ) .and. ( size( DEN_PFROZEN, 2 ) == size( DEN_ALL, 2 ) ) &
                      .and. ( size( cty_mass_mn ) == size( Mspars%CMC%col ) ) .and. ( size( cty_deriv_store, 1 ) >= final_phase ) &
                      .and. ( size( cty_deriv_store, 2 ) == Mdims%cv_nonods )
              end if
          end if
          if ( cfs_den ) cfs_den = .not. ( any( DEN_PFROZEN /= DEN_PFROZEN ) .or. maxval( abs( DEN_PFROZEN ) ) > huge( 1.0 ) &
              .or. minval( DEN_PFROZEN( 1:final_phase, : ) ) <= 0.0 )
          if ( cfs_den ) then
              allocate( cfs_den_save( size( DEN_ALL, 1 ), size( DEN_ALL, 2 ) ) )
              cfs_den_save = DEN_ALL
              DEN_ALL = DEN_PFROZEN
              if ( cfs_th ) then
                  allocate( cfs_denold_save( size( DENOLD_ALL, 1 ), size( DENOLD_ALL, 2 ) ) )
                  cfs_denold_save = DENOLD_ALL
                  do cfs_i = 1, Mdims%nphase
                      DEN_ALL( cfs_i, : ) = DEN_PFROZEN( cfs_i, : ) * cfs_cpn( cfs_i, : )
                      DENOLD_ALL( cfs_i, : ) = old_density%val( 1, cfs_i, : ) * cfs_cpo( cfs_i, : )
                  end do
              end if
          end if
          if ( .not. cfs_den ) then
              cfs_th = .false.; cfs_th_const = .false.; cfs_cpc = 1.0
          end if
          cfs_den_ok = cfs_th
          if ( ( .not. cfs_den_ok ) .and. allocated( cty_den_store ) ) then
              if ( size( cty_den_store, 1 ) >= final_phase .and. size( DEN_ALL, 1 ) >= final_phase &
                  .and. size( cty_den_store, 2 ) == size( DEN_ALL, 2 ) ) &
                  cfs_den_ok = all( DEN_ALL( 1:final_phase, : ) == cty_den_store( 1:final_phase, : ) )
          end if
          cfs_rc = .false.
          if ( is_porous_media .and. Mdims%n_in_pres == 1 .and. final_phase == 1 .and. ( .not. GETCT ) .and. conservative_advection &
              .and. ( ( .not. THERMAL ) .or. cfs_th ) .and. cty_face_side_valid .and. cty_residual_valid .and. cfs_den_ok &
              .and. trim( tracer%name ) /= "PackedPhaseVolumeFraction" .and. ( .not. present_and_true( solving_compositional ) ) ) then
              if ( allocated( cty_residual_store ) ) cfs_rc = cfs_mesh_same &
                  .and. ( size( cty_residual_store, 1 ) == Mdims%npres ) .and. ( size( cty_residual_store, 2 ) == Mdims%cv_nonods )
              if ( freeze_pressure_in_density .and. ( .not. cfs_den ) ) cfs_rc = .false.
          end if
          pipe_face = .false.
          QUAD_OVER_WHOLE_ELE=.FALSE.
          ! Allocate memory for the control volume surface shape functions, etc.
          IF(GETCT) THEN
              ALLOCATE( JCOUNT_KLOC( Mdims%u_nloc ));ALLOCATE( JCOUNT_KLOC2( Mdims%u_nloc ))
              ALLOCATE( ICOUNT_KLOC( Mdims%u_nloc ));ALLOCATE( ICOUNT_KLOC2( Mdims%u_nloc ))
              IF(GET_C_IN_CV_ADVDIF_AND_CALC_C_CV) THEN
                  ALLOCATE( C_JCOUNT_KLOC( Mdims%u_nloc )); ALLOCATE( C_JCOUNT_KLOC2( Mdims%u_nloc ))
                  ALLOCATE( C_ICOUNT_KLOC( Mdims%u_nloc )); ALLOCATE( C_ICOUNT_KLOC2( Mdims%u_nloc ))
              ENDIF
          ENDIF
          DISTCONTINUOUS_METHOD = ( Mdims%cv_nonods == Mdims%totele * Mdims%cv_nloc )
          ! Quadratic elements
          QUAD_ELEMENTS = ( ((Mdims%ndim==2).AND.(Mdims%cv_nloc==6)).or.((Mdims%ndim==3).AND.(Mdims%cv_nloc==10)) )
          !Pointer to permeability
          if ( is_porous_media ) then
              if (present(Permeability_tensor_field)) then
                  perm => Permeability_tensor_field
              else
              perm=>extract_tensor_field(packed_state,"Permeability")
              end if
          end if
          !Initialize Courant number for porous media
          if (present(Courant_number) .and. is_porous_media) Courant_number = 0.
          CVNORMX_ALL=0.0

          ! The procity mapped to the CV nodes
          D1 = ( Mdims%ndim == 1 )
          D3 = ( Mdims%ndim == 3 )
          GETMAT = .TRUE.

          X_SHARE = .FALSE.
          ! Determine FEMT (finite element wise) etc from T (control volume wise)
          ! Also determine the CV mass matrix MASS_CV_PLUS and centre of the CV's XC_CV_ALL
          ! This is for projecting to finite element basis functions...
          IGETCT = 0
          IF ( GETCT ) IGETCT = 1
          GOT_T2=( IGOT_T2 == 1 )
          use_volume_frac_T2=( IGOT_T2 == 1 .or. thermal )
          i_use_volume_frac_t2= 0
          if (use_volume_frac_T2) i_use_volume_frac_t2= 1


          IF ( GOT_T2 .OR. THERMAL) call get_var_from_packed_state( packed_state, &
              PhaseVolumeFraction = T2_ALL, OldPhaseVolumeFraction = T2OLD_ALL )
          !Initialise NFIELD
          NFIELD=0
          if (activate_limiters) then
            ! FOR packing as well as for detemining which variables to apply interface tracking**********
            !          STORE=.TRUE.
            STORE=.FALSE.
            IGOT_T_PACK=.TRUE.
            IGOT_T_CONST=.FALSE.
            IGOT_T_CONST_VALUE=0.0
            ! If we have any bc's then assume we ave a non-uniform field...
            ! SPRINT_TO_DO this now fails if the domain is closed and no BCs are necessary
            !We check new and old values simultaneously of the fields to see if some are constant (to avoid calculating a high order value)
            !We check only density and T2 as possible candidates to be constant, why would it be the tracer???
            !Do not solve a transport equation for a constant field!
            ! DO IPHASE=1,final_phase
            !     IF( SUM(  WIC_T_BC_ALL( :, IPHASE, : ) ) == 0)  &
            !         CALL IS_FIELD_CONSTANT(IGOT_T_CONST(IPHASE,1), IGOT_T_CONST_VALUE(IPHASE,1), T_ALL(IPHASE,:),Mdims%cv_nonods)
            ! END DO
            ! DO IPHASE=1,final_phase
            !     IF( SUM(  WIC_T_BC_ALL( :, IPHASE, : ) ) == 0)  &
            !         CALL IS_FIELD_CONSTANT(IGOT_T_CONST(IPHASE,2), IGOT_T_CONST_VALUE(IPHASE,2), TOLD_ALL(IPHASE,:),Mdims%cv_nonods)
            ! END DO

            do iphase = 1, final_phase
              !Tracer, if prognostic then the value is being modified               !The tracer name includes Packed...
              IGOT_T_CONST(iphase, 1:2) = have_option('/material_phase::['//int2str(iphase-1)//']/scalar_field::'//trim(tracer%name(7:))//'/prescribed')
              !Density, if incompressible then it must be constant (or if boussinesq it is considered constant for transport)
              IGOT_T_CONST(iphase, 3:4) = has_boussinesq_aprox .or. have_option('/material_phase::['//int2str(iphase-1)//']/phase_properties/Density/incompressible')
              !Saturation if we are transporting a multiphase tracer
              IF(use_volume_frac_t2) &
                IGOT_T_CONST(iphase, 5:6) = have_option('/material_phase::['//int2str(iphase-1)//']/scalar_field::PhaseVolumeFraction/prescribed')
            end do

            !If values are constant then we assign those values
            do iphase = 1, final_phase
              if (IGOT_T_CONST(iphase,1)) IGOT_T_CONST_VALUE(iphase,1) = T_ALL(iphase,1)
              if (IGOT_T_CONST(iphase,2)) IGOT_T_CONST_VALUE(iphase,2) = TOLD_ALL(iphase,1)
              if (IGOT_T_CONST(iphase,3)) IGOT_T_CONST_VALUE(iphase,3) = DEN_ALL(iphase,1)
              if (IGOT_T_CONST(iphase,4)) IGOT_T_CONST_VALUE(iphase,4) = DENOLD_ALL(iphase,1)
              IF(use_volume_frac_t2) then
                if (IGOT_T_CONST(iphase,5)) IGOT_T_CONST_VALUE(iphase,5) = T2_ALL(iphase,1)
                if (IGOT_T_CONST(iphase,6)) IGOT_T_CONST_VALUE(iphase,6) = T2OLD_ALL(iphase,1)
              end if
            end do

            DO IFI=1,size(IGOT_T_PACK,2)
                DO IPHASE=1,final_phase
                    IF(.not.IGOT_T_CONST(IPHASE,IFI)) NFIELD=NFIELD+1
                END DO
            END DO

            allocate (DENOIN(NFIELD), CTILIN(NFIELD), DENOOU(NFIELD), CTILOU(NFIELD), FTILIN(NFIELD), FTILOU(NFIELD))
            allocate (FXGI_ALL(Mdims%ndim,NFIELD));allocate (int_UDGI_ALL(Mdims%ndim,NFIELD))
            allocate (A_STAR_X_ALL(Mdims%ndim,NFIELD));allocate (VEC_VEL2(Mdims%ndim,NFIELD))
            allocate (courant_or_minus_one_new(NFIELD));allocate (int_XI_LIMIT(NFIELD));allocate (P_STAR(NFIELD))
            allocate (U_DOT_GRADF_GI(NFIELD));allocate (A_STAR_F(NFIELD));allocate (RESIDGI(NFIELD))
            allocate (ELE_LENGTH_SCALE(NFIELD));allocate (FEMFGI(NFIELD));allocate (RGRAY(NFIELD))
            allocate (DIFF_COEF(NFIELD));allocate (COEF(NFIELD));allocate (RSCALE(NFIELD))
            allocate (COEF2(NFIELD));allocate (FEMFGI_CENT(NFIELD));allocate (FEMFGI_UP(NFIELD));allocate (UBCZERO(NFIELD))

            !If is porous media int_XI_LIMIT = 2 and courant_or_minus_one_new = -1 always!
            if (is_porous_media) then
                int_XI_LIMIT = 2; courant_or_minus_one_new = -1
            end if

            ALLOCATE( DOWNWIND_EXTRAP_INDIVIDUAL( NFIELD ) ) ! To avoid the case of NFIELD=0
            ! This logical needs to be expanded...
            if (NFIELD>0 ) THEN
                DOWNWIND_EXTRAP_INDIVIDUAL = .FALSE.
              IF ( CV_DISOPT>=8 ) DOWNWIND_EXTRAP_INDIVIDUAL = .TRUE.
            ENDIF

            ! Determine IGOT_T_PACK(IPHASE,:):
            IGOT_T_PACK=.FALSE.
            DO ILOOP=1,size(IGOT_T_CONST,2)
                DO IPHASE=1,final_phase
                    IF(.NOT.IGOT_T_CONST(IPHASE,ILOOP)) THEN
                        ! here we might check to see if we have this in the local storage...
                        IGOT_T_PACK(IPHASE,ILOOP)=.TRUE.
                    ENDIF
                END DO
            END DO


            ! F and LOC_U:
            ALLOCATE(LOC_F(NFIELD,Mdims%cv_nloc));ALLOCATE(LOC_FEMF(NFIELD,Mdims%cv_nloc))
            ALLOCATE(SLOC_F(NFIELD,Mdims%cv_snloc));ALLOCATE(SLOC_FEMF(NFIELD,Mdims%cv_snloc))
            ALLOCATE(SLOC2_F(NFIELD,Mdims%cv_snloc));ALLOCATE(SLOC2_FEMF(NFIELD,Mdims%cv_snloc))
            ALLOCATE(LOC_UF(Mdims%ndim,NFIELD,Mdims%u_nloc))
            ALLOCATE( SELE_LOC_WIC_F_BC( NFIELD ) );ALLOCATE( SLOC_SUF_F_BC(NFIELD, Mdims%cv_snloc) )
            ! limiting values...
            ALLOCATE( FUPWIND_IN( NFIELD ) );ALLOCATE( FUPWIND_OUT( NFIELD ) )
            ! limiting and upwinding:
            ALLOCATE( LIMF( NFIELD ) );ALLOCATE( F_INCOME( NFIELD ), F_NDOTQ( NFIELD ) )
            ALLOCATE( F_CV_NODJ( NFIELD ) , F_CV_NODI( NFIELD ))
        end if

          !###############Conditional allocations######################
          LIMT_HAT=0.0
          IF ( VAD_activated) THEN

              ALLOCATE( CAP_DIFFUSION( final_phase, Mdims%mat_nonods ) )
              !Introduce the information in CAP_DIFFUSION
              CAP_DIFFUSION = 0.!Initialize to zero just in case
              do ele = 1, Mdims%totele
                  do CV_ILOC = 1, Mdims%cv_nloc
                      CV_NODI = ndgln%cv(CV_ILOC + (ele-1) * Mdims%cv_nloc)
                      MAT_NODI = ndgln%mat(CV_ILOC + (ele-1) * Mdims%cv_nloc)
                      CAP_DIFFUSION(Phase_with_Pc, MAT_NODI) = &
                          - T_ALL(Phase_with_Pc, CV_NODI) * VAD_parameter(CV_NODI)
                  end do
              end do
          ENDIF

          ndotq = 0. ! ;         ndotqold = 0.
          ! variables for get_int_tden********************

!###############################FROM HERE###############################
          if (activate_limiters) then
            psi(1)%ptr=>tracer
            psi(2)%ptr=>old_tracer
            FEM_IT=2
            if (.not. is_constant(density)) then
                psi(FEM_IT+1)%ptr=>density
                FEM_IT=FEM_IT+1
            end if
            if (.not. is_constant(old_density)) then
                psi(FEM_IT+1)%ptr=>old_density
                FEM_IT=FEM_IT+1
            end if
            if (present(saturation)) then
                if (.not. is_constant(saturation)) then
                    psi(FEM_IT+1)%ptr=>saturation
                    FEM_IT=FEM_IT+1
                end if
                if (.not. is_constant(old_saturation)) then
                    psi(FEM_IT+1)%ptr=>old_saturation
                    FEM_IT=FEM_IT+1
                end if
            end if
            do i=1,FEM_IT
                if (has_tensor_field(packed_state,&
                    GetFEMName(psi(i)%ptr))) then
                    fempsi(i)%ptr=>extract_tensor_field(packed_state,&
                        GetFEMName(psi(i)%ptr))
                else
                    allocate(fempsi(i)%ptr)
                    call allocate(fempsi(i)%ptr,psi(i)%ptr%mesh,"FEMPSI"//trim(psi(i)%ptr%name),&
                        dim=psi(i)%ptr%dim)
                end if
            end do
            psi_int(1)%ptr=>extract_vector_field(packed_state,"CVIntegral")
            psi_ave(1)%ptr=>extract_vector_field(packed_state,"CVBarycentre")
            vfield => extract_vector_field(packed_state,"MASS_ELE")
            MASS_ELE => vfield%val(1,:)
            call PROJ_CV_TO_FEM(packed_state, &!For porous media we are just pointing memory from PSI to FEMPSI
                FEMPSI(1:FEM_IT),PSI(1:FEM_IT), &!we need to get rid of all of this... check if for inertia is there any gain at all
                Mdims, CV_GIdims, CV_funs, Mspars, ndgln, &
              IGETCT, X_ALL, MASS_ELE, MASS_MN_PRES, &
                tracer,PSI_AVE, PSI_INT, activate_limiters = .true.)
            !sprint_to_do!use the pointers instead! pointer?
            XC_CV_ALL  => psi_ave(1)%ptr%val
            MASS_CV    => psi_int(1)%ptr%val(1,:)
            FEMT_ALL   = FEMPSI(1)%ptr%val(1,1:final_phase,:)
            FEMTOLD_ALL= FEMPSI(2)%ptr%val(1,1:final_phase,:)
            FEM_IT     = 3 !<-----------------WHY DO WE SET IT TO 3 ?
            if (.not. is_constant(density)) then
                FEMDEN_ALL=psi(FEM_IT)%ptr%val(1,1:final_phase,:)
                if (is_porous_media) then
                    tfield => extract_tensor_field( packed_state, "PackedDensity" )
                else
                tfield => extract_tensor_field( packed_state, "PackedFEDensity" )
                end if
                tfield%val = psi(FEM_IT)%ptr%val
                FEM_IT=FEM_IT+1
            else
                FEMDEN_ALL=density%val(1,1:final_phase,:)
            end if
            if (.not. is_constant(old_density)) then
                FEMDENOLD_ALL=psi(FEM_IT)%ptr%val(1,1:final_phase,:)
                FEM_IT=FEM_IT+1
            else
                FEMDENOLD_ALL=old_density%val(1,1:final_phase,:)
            end if
            if (freeze_pressure_in_density) then
                FEMDEN_ALL = DEN_PFROZEN(1:final_phase, :)
            end if
            if ( cfs_th ) then
                FEMDEN_ALL = DEN_ALL(1:final_phase, :)
                FEMDENOLD_ALL = DENOLD_ALL(1:final_phase, :)
            end if

            IF ( present(saturation) ) then
                if (.not. is_constant(saturation)) then
                    FEMT2_ALL=psi(FEM_IT)%ptr%val(1,1:final_phase,:)
                    FEM_IT=FEM_IT+1
                else
                    FEMT2_ALL=saturation%val(1,1:final_phase,:)
                end if
                if (.not. is_constant(old_saturation)) then
                    FEMt2OLD_ALL=psi(FEM_IT)%ptr%val(1,1:final_phase,:)
                    FEM_IT=FEM_IT+1
                else
                    FEMt2OLD_ALL=old_saturation%val(1,1:final_phase,:)
                end if
            end IF
            do i=1,FEM_IT-1!<==============WHY TO -1
                if (fempsi(i)%ptr%name(1:6)=='FEMPSI') then
                    call deallocate(fempsi(i)%ptr)
                    deallocate(fempsi(i)%ptr)
                end if
            end do
            !###############################TO HERE###############################
            !IS ALL RUBBISH AND NEEDS TO BE REDONE; THERE IS A QUESTION MARK ON THE NEED OF CREATING A FE REPRESENTATION OF THE FIELDS
            !CERTAINLY FOR POROUS MEDIA IT IS USELESS AND CURRENTLY IN THIS SECTION WE ARE COPYING FIELDS FOR THE SAKE OF IT...
            !THE ONLY USEFUL PART CURRENTLY IS THE CALCULATION OF THE BARYCENTRES AND VOLUMES
            !##############################################################################
        else
          psi_int(1)%ptr=>extract_vector_field(packed_state,"CVIntegral")
          psi_ave(1)%ptr=>extract_vector_field(packed_state,"CVBarycentre")
          vfield => extract_vector_field(packed_state,"MASS_ELE")
          MASS_ELE => vfield%val(1,:)
          XC_CV_ALL => psi_ave(1)%ptr%val
          MASS_CV   => psi_int(1)%ptr%val(1,:)
          !This works because GETCT is the first call and therefore we will have later on masses and barycenters
          if (.not.associated(CV_funs%CV2FE%refcount) .or. .not. is_porous_media) then!This is true after adapt and at the beginning
            psi(1)%ptr=>tracer
            psi(2)%ptr=>old_tracer
            call PROJ_CV_TO_FEM(packed_state, &!For porous media we are just pointing memory from PSI to FEMPSI
                FEMPSI(1:2),PSI(1:2), &!we need to get rid of all of this... check if for inertia is there any gain at all
                Mdims, CV_GIdims, CV_funs, Mspars, ndgln, &
                IGETCT, X_ALL, MASS_ELE, MASS_MN_PRES, &
                tracer,PSI_AVE, PSI_INT)
          end if
        end if

        !Store mass_CV in packed_state. Ideally we would do this somewhere else, but here we are...
          IF (PRESENT(MASS_ELE_TRANSP)) &
              MASS_ELE_TRANSP = MASS_ELE

        ! Calculate MEAN_PORE_CV
        MEAN_PORE_CV = 0.0 ; SUM_CV = 0.0
        DO ELE = 1, Mdims%totele
          DO CV_ILOC = 1, Mdims%cv_nloc
            CV_INOD = ndgln%cv( ( ELE - 1 ) * Mdims%cv_nloc + CV_ILOC )
            SUM_CV( CV_INOD ) = SUM_CV( CV_INOD ) + MASS_ELE( ELE )
            MEAN_PORE_CV( :, CV_INOD ) = MEAN_PORE_CV( :, CV_INOD ) + &
            MASS_ELE( ELE ) * VOLFRA_PORE( :, ELE )
          END DO
        END DO
        DO IPRES = 1, Mdims%npres
          MEAN_PORE_CV(IPRES,:) = MEAN_PORE_CV(IPRES,:) / SUM_CV
          MEAN_PORE_CV_TOTAL(IPRES,:) = MEAN_PORE_CV(IPRES,:) ! dummy, if not. have_porosity_total
        END DO
        MeanPoreCV=>extract_vector_field(packed_state,"MeanPoreCV")
        MeanPoreCV%val=MEAN_PORE_CV
        MeanPoreCV_total=>extract_vector_field(packed_state,"MeanPoreCV_total")
        MeanPoreCV_total%val=MEAN_PORE_CV ! dummy, if not. have_porosity_total

        if ( .not. have_been_read ) then
          have_porosity_total = have_option("/porous_media/porous_properties/scalar_field::porosity_total")
          have_been_read = .true.
        end if

        ! Calculate MEAN_PORE_CV_TOTAL
        if (have_porosity_total) then
          MEAN_PORE_CV_TOTAL = 0.0 ; SUM_CV = 0.0
          DO ELE = 1, Mdims%totele
            DO CV_ILOC = 1, Mdims%cv_nloc
              CV_INOD = ndgln%cv( ( ELE - 1 ) * Mdims%cv_nloc + CV_ILOC )
              SUM_CV( CV_INOD ) = SUM_CV( CV_INOD ) + MASS_ELE( ELE )
              MEAN_PORE_CV_TOTAL( :, CV_INOD ) = MEAN_PORE_CV_TOTAL( :, CV_INOD ) + &
              MASS_ELE( ELE ) * VOLFRA_PORE_TOTAL( :, ELE )
            END DO
          END DO
          DO IPRES = 1, Mdims%npres
            MEAN_PORE_CV_TOTAL(IPRES,:) = MEAN_PORE_CV_TOTAL(IPRES,:) / SUM_CV
          END DO
          MeanPoreCV_total%val=MEAN_PORE_CV_TOTAL
        end if

        if (activate_limiters) then
          ALLOCATE( T2UPWIND_MAT_ALL( 1*i_use_volume_frac_t2:final_phase*i_use_volume_frac_t2, Mspars%small_acv%ncol* i_use_volume_frac_t2), T2OLDUPWIND_MAT_ALL( 1*i_use_volume_frac_t2:final_phase*i_use_volume_frac_t2, Mspars%small_acv%ncol*i_use_volume_frac_t2 ) )
          IF ( CV_DISOPT < 5 ) THEN
              ! Isotropic limiting - calculate far field upwind maticies...
              CALL ISOTROPIC_LIMITER_ALL( &
                  ! FOR SUB SURRO_CV_MINMAX:
                  T_ALL, TOLD_ALL, T2_ALL, T2OLD_ALL, DEN_ALL, DENOLD_ALL, i_use_volume_frac_t2, final_phase, Mdims%cv_nonods, Mspars%small_acv%ncol, Mspars%small_acv%mid, Mspars%small_acv%fin, Mspars%small_acv%col, &
                  Mdims%stotel, Mdims%cv_snloc, ndgln%suf_cv, SUF_T_BC_ALL, SUF_T2_BC_ALL, SUF_D_BC_ALL, WIC_T_BC_ALL, WIC_T2_BC_ALL, WIC_D_BC_ALL, &
                  MASS_CV, &
                  ! FOR SUB CALC_LIMIT_MATRIX_MAX_MIN:
                  TOLDUPWIND_MAT_ALL, DENOLDUPWIND_MAT_ALL, T2OLDUPWIND_MAT_ALL, &
                  TUPWIND_MAT_ALL, DENUPWIND_MAT_ALL, T2UPWIND_MAT_ALL )
          ELSE
              use_reflect = have_option("/numerical_methods/use_reflect_method")
              CALL CALC_ANISOTROP_LIM( &
                  ! Caculate the upwind values stored in matrix form...
                  Mmat, T_ALL,TOLD_ALL,DEN_ALL,DENOLD_ALL,T2_ALL,T2OLD_ALL, &
                  FEMT_ALL,FEMTOLD_ALL,FEMDEN_ALL,FEMDENOLD_ALL,FEMT2_ALL,FEMT2OLD_ALL, (Mdims%cv_nonods.NE.Mdims%x_nonods), &
                  TUPWIND_MAT_ALL, TOLDUPWIND_MAT_ALL, DENUPWIND_MAT_ALL, DENOLDUPWIND_MAT_ALL, &
                  T2UPWIND_MAT_ALL, T2OLDUPWIND_MAT_ALL, &
                  i_use_volume_frac_t2,final_phase,Mdims%cv_nonods,Mdims%cv_nloc,Mdims%totele,ndgln%cv, &
                  Mspars%small_acv%fin,Mspars%small_acv%mid,Mspars%small_acv%col,Mspars%small_acv%ncol, &
                  ndgln%x,Mdims%x_nonods,Mdims%ndim, &
                  X_ALL, XC_CV_ALL, use_reflect)
          END IF
        end if
          !Obtain elements surrounding an element (FACE_ELE) only if it is not stored yet
          if (.not. associated(Mmat%FACE_ELE)) then
            allocate(Mmat%FACE_ELE(CV_GIdims%nface, Mdims%totele))
            Mmat%FACE_ELE = 0.
            CALL CALC_FACE_ELE( Mmat%FACE_ELE, Mdims%totele, Mdims%stotel, CV_GIdims%nface, &
            Mspars%ELE%fin, Mspars%ELE%col, Mdims%cv_nloc, Mdims%cv_snloc, Mdims%cv_nonods, ndgln%cv, ndgln%suf_cv, &
            CV_funs%cv_sloclist, Mdims%x_nloc, ndgln%x )
          end if
          IF ( GOT_DIFFUS) THEN
            ! Create a dummy Z dimension if X_ALL is 2D
            if (size(X_ALL, 1) >= 3) then
                X_3 => X_ALL(3, :)
            else
                allocate(X_3(size(X_ALL, 2)))
                X_3 = 0.0
            end if
            if (activate_limiters) then
             CALL DG_DERIVS_ALL( FEMT_ALL, FEMTOLD_ALL, &
                 DTX_ELE_ALL, DTOLDX_ELE_ALL, &
                 Mdims%ndim, final_phase, Mdims%totele, ndgln%cv, &
                 ndgln%x, Mdims%x_nloc, ndgln%x,&
                 CV_GIdims%cv_ngi, Mdims%cv_nloc, CV_funs%CVWEIGHT, &
                 CV_funs%CVFEN, CV_funs%CVFENLX_ALL(1,:,:), CV_funs%CVFENLX_ALL(2,:,:), CV_funs%CVFENLX_ALL(3,:,:), &
                 CV_funs%CVFEN, CV_funs%CVFENLX_ALL(1,:,:), CV_funs%CVFENLX_ALL(2,:,:), CV_funs%CVFENLX_ALL(3,:,:), &
                 Mdims%x_nonods, X_ALL(1,:),X_ALL(2,:),X_3, &
                 CV_GIdims%nface, Mmat%FACE_ELE, CV_funs%cv_sloclist, CV_funs%cv_sloclist, Mdims%cv_snloc, Mdims%cv_snloc, WIC_T_BC_ALL, SUF_T_BC_ALL, &
                 CV_GIdims%sbcvngi, CV_funs%sbcvfen, CV_funs%sbcvfeweigh, &
                 CV_funs%sbcvfen, CV_funs%sbcvfenslx, CV_funs%sbcvfensly )
            else
               CALL DG_DERIVS_ALL( T_ALL, TOLD_ALL, &
               DTX_ELE_ALL, DTOLDX_ELE_ALL, &
               Mdims%ndim, final_phase, Mdims%totele, ndgln%cv, &
               ndgln%x, Mdims%x_nloc, ndgln%x,&
               CV_GIdims%cv_ngi, Mdims%cv_nloc, CV_funs%CVWEIGHT, &
               CV_funs%CVFEN, CV_funs%CVFENLX_ALL(1,:,:), CV_funs%CVFENLX_ALL(2,:,:), CV_funs%CVFENLX_ALL(3,:,:), &
               CV_funs%CVFEN, CV_funs%CVFENLX_ALL(1,:,:), CV_funs%CVFENLX_ALL(2,:,:), CV_funs%CVFENLX_ALL(3,:,:), &
               Mdims%x_nonods, X_ALL(1,:),X_ALL(2,:),X_3, &
               CV_GIdims%nface, Mmat%FACE_ELE, CV_funs%cv_sloclist, CV_funs%cv_sloclist, Mdims%cv_snloc, Mdims%cv_snloc, WIC_T_BC_ALL, SUF_T_BC_ALL, &
               CV_GIdims%sbcvngi, CV_funs%sbcvfen, CV_funs%sbcvfeweigh, &
               CV_funs%sbcvfen, CV_funs%sbcvfenslx, CV_funs%sbcvfensly )
            end if
            if (size(X_ALL, 1) < 3) then
                deallocate(X_3)
            end if
          end if
          !     =============== DEFINE THETA FOR TIME-STEPPING ===================
          ! Define the type of time integration:
          ! Timopt is 0 if CV_DISOPT is even (theta specified);
          ! Timopt is 1 if CV_DISOPT is odd (non-linear theta scheme)
          TIMOPT = MOD( CV_DISOPT, 2 )
          FTHETA = CV_THETA
          IF ( GETCT ) THEN ! Obtain the CV discretised Mmat%CT eqns plus RHS
              call zero(Mmat%CT_RHS)
              Mmat%CT = 0.0
              if ( got_free_surf .and. .not.FEM_continuity_equation ) MASS_SUF=0.0
              if ( Mmat%CV_pressure ) MASS_SUF=0.0
          END IF
          IF ( GETCV_DISC ) THEN ! Obtain the CV discretised advection/diffusion eqns
              call zero(Mmat%CV_RHS)
              IF ( GETMAT ) THEN
                  call zero(Mmat%petsc_ACV)
              END IF
          END IF
          GET_GTHETA = .FALSE.
          IF ( logical_igot_theta_flux ) THEN
              IF ( GET_THETA_FLUX ) THEN
                  THETA_FLUX = 0.0
                  ONE_M_THETA_FLUX = 0.0
                  if(integrate_other_side) then
                      THETA_FLUX_J = 0.0
                      ONE_M_THETA_FLUX_J = 0.0
                  endif
                  !            IF ( IGOT_T2 == 1 ) THEN
                  IF ( GOT_T2 ) THEN
                      GET_GTHETA = .TRUE.
                      THETA_GDIFF = 0.0
                  END IF
              END IF
          END IF
          GLOBAL_FACE = 0
          cfs_store = .false.; cfs_reuse = .false.
          if ( is_porous_media .and. Mdims%n_in_pres == 1 ) then
              cfs_ngp = CV_funs%findgpts( Mdims%cv_nloc + 1 ) - CV_funs%findgpts( 1 )
              if ( GETCT ) then
                  if ( allocated( cty_face_side ) ) then
                      if ( size( cty_face_side, 1 ) /= Mdims%nphase .or. size( cty_face_side, 2 ) /= Mdims%totele * cfs_ngp &
                          .or. size( cty_face_side, 3 ) /= 5 ) deallocate( cty_face_side )
                  end if
                  if ( .not. allocated( cty_face_side ) ) allocate( cty_face_side( Mdims%nphase, Mdims%totele * cfs_ngp, 5 ) )
                  cty_face_side_valid = .false.
                  cfs_store = .true.
              else if ( trim( tracer%name ) /= "PackedPhaseVolumeFraction" .and. ( .not. present_and_true( solving_compositional ) ) ) then
                  cfs_reuse = cfs_mesh_same .and. ( final_phase <= cty_face_side_nphase )
              end if
          end if

          if ( compute_outfluxes) then
              !Initialise mass conservation check; calculation of porevolume
              call mass_conservation_check_and_outfluxes(calculate_mass_delta, outfluxes, DEN_ALL, 1)
          endif


          !Allocate derivatives of the shape functions
          call allocate_multi_dev_shape_funs(CV_funs%scvfenlx_all, CV_funs%sufenlx_all, SdevFuns)

          ! The above leads to CV_funs%NX_ALL equaling always to zero, which makes the negative diffusion ZERO (GET_INT_T_DEN_new( LIMF ))
          ! In order to fix this, we use FE_funs - only when we calculate negative diffusion coefficient (cv_disopt >= 8_. [INTRO_NX_ALL]
          if (NFIELD>0 ) THEN
              IF( DOWNWIND_EXTRAP_INDIVIDUAL( NFIELD ) ) THEN
    	            !Calculate the gauss integer numbers
                  call retrieve_ngi( FE_GIdims, Mdims, Mdisopt%cv_ele_type, quad_over_whole_ele = .false. )

                  !! Compute reference shape functions
                  call allocate_multi_shape_funs( FE_funs, Mdims, FE_GIdims )
                  call cv_fem_shape_funs( FE_funs, Mdims, FE_GIdims, Mdisopt%cv_ele_type, quad_over_whole_ele = .false. )
                  call allocate_multi_dev_shape_funs(FE_funs%scvfenlx_all, FE_funs%sufenlx_all, FSdevFuns)
              END IF
          endif

          !###########################################
          Loop_Elements: DO ELE = 1, Mdims%totele
              if (IsParallel()) then
                  if (.not. assemble_ele(tracer,ele)) then
                      skip=.true.
                      neighbours=>ele_neigh(tracer,ele)
                      do nb=1,size(neighbours)
                          if (neighbours(nb)<=0) cycle
                          if (assemble_ele(tracer,neighbours(nb))) then
                              skip=.false.
                              exit
                          end if
                      end do
                      if (skip) cycle
                  end if
              end if

              if (activate_limiters) then
                ! Generate some local F variables ***************
                DO CV_KLOC = 1, Mdims%cv_nloc
                    CV_NODK = ndgln%cv( ( ELE - 1 ) * Mdims%cv_nloc + CV_KLOC )

                    ! loc_f
                    call PACK_LOC_ALL( LOC_F(:, CV_KLOC), T_ALL, TOLD_ALL, DEN_ALL, DENOLD_ALL, &
                      T2_ALL, T2OLD_ALL, IGOT_T_PACK, use_volume_frac_T2, 1, final_phase, cv_nodk )

                    ! for FEM variables...
                    call PACK_LOC_ALL( LOC_FEMF(:, CV_KLOC), FEMT_ALL, FEMTOLD_ALL, FEMDEN_ALL, FEMDENOLD_ALL, &
                      FEMT2_ALL, FEMT2OLD_ALL, IGOT_T_PACK, use_volume_frac_T2, 1, final_phase, cv_nodk )
                    ! loc_femt:
                    LOC_FEMT(:, CV_KLOC) = FEMT_ALL(:, CV_NODK)
                    LOC_FEMTOLD(:, CV_KLOC) = FEMTOLD_ALL(:, CV_NODK)
                    IF ( use_volume_frac_t2 ) THEN
                        LOC_FEMT2(:, CV_KLOC) = FEMT2_ALL(:, CV_NODK)
                        LOC_FEMT2OLD(:, CV_KLOC) = FEMT2OLD_ALL(:, CV_NODK)
                    END IF
                END DO
                DO U_KLOC = 1, Mdims%u_nloc
                    U_NODK = ndgln%u( ( ELE - 1 ) * Mdims%u_nloc + U_KLOC )
                    ! LOC_UF
                    IPT=1
                    IFI=1
                    DO ILOOP=1,size(IGOT_T_PACK,2)/2
                        DO IPHASE=1,final_phase
                            IF(IGOT_T_PACK(IPHASE,IFI)) THEN ! T:
                                LOC_UF(:, IPT, U_KLOC) =   U_ALL( :, IPHASE, U_NODK )
                                IPT=IPT+1
                            END IF
                        END DO
                        IFI=IFI+1
                        DO IPHASE=1,final_phase
                            IF(IGOT_T_PACK(IPHASE,IFI)) THEN ! Told:
                                if(correct_method_petrov_method) then
                                    LOC_UF(:, IPT, U_KLOC) =   NUOLD_ALL( :, IPHASE, U_NODK )
                                else
                                    LOC_UF(:, IPT, U_KLOC) =   U_ALL( :, IPHASE, U_NODK )
                                endif
                                IPT=IPT+1
                            END IF
                        END DO
                        IFI=IFI+1
                    END DO
                END DO
              end if

              !Local copies of U
              DO U_KLOC = 1, Mdims%u_nloc
                U_NODK = ndgln%u( ( ELE - 1 ) * Mdims%u_nloc + U_KLOC )
                LOC_U( :, :, U_KLOC)=U_ALL( :, 1:final_phase, U_NODK)
                LOC_NU( :, :, U_KLOC)=NU_ALL( :, 1:final_phase, U_NODK)
                LOC_NUOLD( :, :, U_KLOC)=NUOLD_ALL( :, 1:final_phase, U_NODK)
              END DO
              Loop_CV_ILOC: DO CV_ILOC = 1, Mdims%cv_nloc ! Loop over the nodes of the element

                  ! Global node number of the local node
                  CV_NODI = ndgln%cv( ( ELE - 1 ) * Mdims%cv_nloc + CV_ILOC )
                  X_NODI = ndgln%x( ( ELE - 1 ) * Mdims%x_nloc  + CV_ILOC )
                  MAT_NODI = ndgln%mat( ( ELE - 1 ) * Mdims%cv_nloc + CV_ILOC )
                  IMID = Mspars%small_acv%mid(CV_NODI)

                  ! Generate some local variables to reduce slicing (sprint_to_do this is a waste...)
                  if (activate_limiters) F_CV_NODI= LOC_F(:, CV_ILOC)
                  LOC_T_I = T_ALL(1:final_phase, cv_nodi); LOC_TOLD_I = TOLD_ALL(1:final_phase, cv_nodi)
                  LOC_DEN_I =DEN_ALL(1:final_phase, cv_nodi); LOC_DENOLD_I = DENOLD_ALL(1:final_phase, cv_nodi)
                  if (use_volume_frac_T2) then
                    LOC_T2_I = T2_ALL(1:final_phase, cv_nodi); LOC_T2OLD_I = T2OLD_ALL(1:final_phase, cv_nodi)
                  end if
                  ! Loop over quadrature (gauss) points in ELE neighbouring ILOC
                  Loop_GCOUNT: DO GCOUNT = CV_funs%findgpts( CV_ILOC ), CV_funs%findgpts( CV_ILOC + 1 ) - 1
                      ! CV_funs%colgpts stores the local Gauss-point number in the ELE
                      GI = CV_funs%colgpts( GCOUNT )
                      ! Get the neighbouring node for node ILOC and Gauss point GI
                      CV_JLOC = CV_funs%cv_neiloc( CV_ILOC, GI )
                      ELE2 = 0
                      SELE = 0
                      CV_SILOC=0
                      INTEGRAT_AT_GI = .TRUE.
                      U_OTHER_LOC=0
                      ! CV_OTHER_LOC=0
                      Conditional_CheckingNeighbourhood: IF ( CV_JLOC == -1 ) THEN
                          ! We are on the boundary or next to another element.  Determine CV_OTHER_LOC
                          ! CV_funs%cvfem_on_face(CV_KLOC,GI)=.TRUE. if CV_KLOC is on the face that GI is centred on.
                          ! Look for these nodes on the other elements.
                          CALL FIND_OTHER_SIDE( CV_OTHER_LOC, Mdims%cv_nloc, U_OTHER_LOC, Mdims%u_nloc, &
                              MAT_OTHER_LOC, INTEGRAT_AT_GI, &
                              Mdims%x_nloc, Mdims%xu_nloc, ndgln%x, ndgln%xu, &
                              Mdims%cv_snloc, CV_funs%cvfem_on_face( :, GI ), X_SHARE, ELE, ELE2,  &
                              Mspars%ELE%fin, Mspars%ELE%col, DISTCONTINUOUS_METHOD )

                          IF ( INTEGRAT_AT_GI ) THEN
                              CV_JLOC = CV_OTHER_LOC( CV_ILOC )
                              SELE = 0
                              ELE3=0
                              IF ( CV_JLOC == 0 ) THEN ! We are on the boundary of the domain or subdomain
                                  CV_JLOC = CV_ILOC
                                  ! Calculate SELE, CV_SILOC, U_SLOC2LOC, CV_SLOC2LOC
                                  CALL CALC_SELE( ELE, ELE3, SELE, CV_SILOC, CV_ILOC, U_SLOC2LOC, CV_SLOC2LOC, &
                                      Mmat%FACE_ELE, GI, CV_funs, Mdims, CV_GIdims,&
                                      ndgln%cv, ndgln%u, ndgln%suf_cv, ndgln%suf_u )
                              END IF
                              INTEGRAT_AT_GI = .NOT.( (ELE==ELE2) .AND. (SELE==0) )
                          END IF
                      END IF Conditional_CheckingNeighbourhood
                      !Avoid integrating across the middle of a CV on the boundaries of elements
                      !For disconditnuous pressure this is always true
                      Conditional_integration: IF ( INTEGRAT_AT_GI ) THEN
                          between_elements = (ELE2 /= 0) .AND. (ELE2 /= ELE)
                          on_domain_boundary = ( SELE /= 0 )
                          IF ( between_elements ) THEN
                              CV_NODJ = ndgln%cv( ( ELE2 - 1 ) * Mdims%cv_nloc + CV_JLOC )
                              X_NODJ = ndgln%x( ( ELE2 - 1 ) * Mdims%cv_nloc + CV_JLOC )
                              MAT_NODJ = ndgln%mat( ( ELE2 - 1 ) * Mdims%cv_nloc + CV_JLOC )
                          ELSE
                              CV_NODJ = ndgln%cv( ( ELE - 1 )  * Mdims%cv_nloc + CV_JLOC )
                              X_NODJ = ndgln%x( ( ELE - 1 )  * Mdims%cv_nloc + CV_JLOC )
                              MAT_NODJ = ndgln%mat( ( ELE - 1 )  * Mdims%cv_nloc + CV_JLOC )
                          END IF

                          permeability_jump = .false.
                          !For the discontinuous formulation we want to use the discontinuous method only where there is a permeability jump
                          !elsewhere the normal method should work better as it is also more reliable
                          if (is_porous_media .and. between_elements) then
                            permeability_jump = abs(perm%val(1,1,ele) - perm%val(1,1,ele2)) > RM8 * max(abs(perm%val(1,1,ele)), abs(perm%val(1,1,ele2)))
                          end if
                          !Create local variables to reduce slicing
                          LOC_T_J = T_ALL(1:final_phase, cv_nodj); LOC_TOLD_J = TOLD_ALL(1:final_phase, cv_nodj)
                          LOC_DEN_J =DEN_ALL(1:final_phase, cv_nodj); LOC_DENOLD_J = DENOLD_ALL(1:final_phase, cv_nodj)
                          if (use_volume_frac_T2) then
                            LOC_T2_J = T2_ALL(1:final_phase, cv_nodj); LOC_T2OLD_J = T2OLD_ALL(1:final_phase, cv_nodj)
                          end if

                          if((.not.integrate_other_side).or.(CV_NODJ >= CV_NODI)) then
                              ! this is for DG and boundaries of the domain
                              IF( between_elements ) THEN ! this is for DG
                                  ! Calculate U_SLOC2LOC, CV_SLOC2LOC:
                                  CV_SKLOC=0
                                  DO CV_KLOC=1,Mdims%cv_nloc
                                      CV_KLOC2 = CV_OTHER_LOC( CV_KLOC )
                                      IF(CV_KLOC2.NE.0) THEN
                                          CV_SKLOC=CV_SKLOC+1
                                          CV_SLOC2LOC(CV_SKLOC)=CV_KLOC
                                          SHAPE_CV_SNL(CV_SKLOC) = CV_funs%scvfen(CV_KLOC,GI)
                                      ENDIF
                                  END DO
                                  U_SKLOC=0
                                  DO U_KLOC=1,Mdims%u_nloc
                                      U_KLOC2 = U_OTHER_LOC( U_KLOC )
                                      IF(U_KLOC2.NE.0) THEN
                                          U_SKLOC=U_SKLOC+1
                                          U_SLOC2LOC(U_SKLOC)=U_KLOC
                                      ENDIF
                                  END DO
                              ENDIF ! ENDOF IF( between_elements ) THEN
                              integrate_other_side_and_not_boundary = integrate_other_side.and.(SELE.LE.0)
                              GLOBAL_FACE = GLOBAL_FACE + 1
                              JMID = Mspars%small_acv%mid(CV_NODJ)
                              ! Calculate the control volume normals at the Gauss pts. Internal subroutine for speed
                              CALL SCVDETNX( Mdims, ndgln, X_ALL, CV_funs, CV_GIdims, on_domain_boundary, between_elements, &
                                    ELE, GI, SdevFuns%DETWEI, CVNORMX_ALL,XC_CV_ALL( :, CV_NODI ), X_NODI, X_NODJ)
                              !Obtain the list of neighbouring nodes
                              IF( GETCT ) call get_neigbouring_lists(JCOUNT_KLOC, ICOUNT_KLOC, JCOUNT_KLOC2 ,ICOUNT_KLOC2,&
                                                              C_JCOUNT_KLOC, C_ICOUNT_KLOC, C_JCOUNT_KLOC2, C_ICOUNT_KLOC2 )

                              ! Compute the distance HDC between the nodes either side of the CV face
                              ! (this is needed to compute the local courant number and the non-linear theta)
                              IF ( on_domain_boundary) THEN
                                  HDC = SQRT( SUM( (XC_CV_ALL(1:Mdims%ndim,CV_NODI)-X_ALL(1:Mdims%ndim,X_NODI))**2) )
                              ELSE
                                  HDC = SQRT( SUM( (XC_CV_ALL(1:Mdims%ndim,CV_NODI)-XC_CV_ALL(1:Mdims%ndim,CV_NODJ))**2) )
                              END IF
                              DO COUNT = Mspars%small_acv%fin( CV_NODI ), Mspars%small_acv%fin( CV_NODI + 1 ) - 1
                                  IF ( Mspars%small_acv%col( COUNT ) == CV_NODJ ) THEN
                                      count_out = COUNT
                                      EXIT
                                  END IF
                              END DO
                              DO COUNT = Mspars%small_acv%fin( CV_NODJ ), Mspars%small_acv%fin( CV_NODJ + 1 ) - 1
                                  IF ( Mspars%small_acv%col( COUNT ) == CV_NODI ) THEN
                                      count_in = COUNT
                                      EXIT
                                  END IF
                              END DO
                               ! Generate some local F variables ***************
                              if (activate_limiters) then
                                IPT=1; F_CV_NODJ = 0.
                                CALL PACK_LOC( F_CV_NODJ, LOC_T_J,    final_phase, IPT, IGOT_T_PACK(:,1) )
                                CALL PACK_LOC( F_CV_NODJ, LOC_TOLD_J, final_phase, IPT, IGOT_T_PACK(:,2) )
                                CALL PACK_LOC( F_CV_NODJ, LOC_DEN_J,  final_phase, IPT, IGOT_T_PACK(:,3) )
                                CALL PACK_LOC( F_CV_NODJ,LOC_DENOLD_J,final_phase, IPT, IGOT_T_PACK(:,4) )
                                IF(use_volume_frac_T2) THEN
                                    CALL PACK_LOC( F_CV_NODJ, LOC_T2_J,    final_phase, IPT, IGOT_T_PACK(:,5) )
                                    CALL PACK_LOC( F_CV_NODJ, LOC_T2OLD_J, final_phase, IPT, IGOT_T_PACK(:,6) )
                                ENDIF
                                !Compact alternative that for some reason is messing up the memory... (it is doing the same!!!)
                                ! call PACK_LOC_ALL( F_CV_NODJ, LOC_T_J, LOC_TOLD_J, LOC_DEN_J, LOC_DENOLD_J, &
                                !   LOC_T2_J, LOC_T2OLD_J, IGOT_T_PACK, use_volume_frac_T2, final_phase )

                                ! local surface information***********
                                IF( between_elements .or. on_domain_boundary ) THEN
                                    DO CV_SKLOC = 1, Mdims%cv_snloc
                                        CV_KLOC = CV_SLOC2LOC( CV_SKLOC )
                                        SLOC_F(:, CV_SKLOC) = LOC_F(:, CV_KLOC)
                                        SLOC_FEMF(:, CV_SKLOC) = LOC_FEMF(:, CV_KLOC)
                                        !                   IF(ELE2>0) THEN
                                        IF(between_elements) THEN
                                            CV_KLOC2 = CV_OTHER_LOC( CV_KLOC )
                                            CV_NODK2 = ndgln%cv( ( ELE2 - 1 ) * Mdims%cv_nloc + CV_KLOC2 )
                                            call PACK_LOC_ALL( SLOC2_F(:, CV_SKLOC), T_ALL, TOLD_ALL, DEN_ALL, DENOLD_ALL, &
                                              T2_ALL, T2OLD_ALL, IGOT_T_PACK, use_volume_frac_T2, 1, final_phase, CV_NODK2 )
                                            !FEM representation of F
                                            call PACK_LOC_ALL( SLOC2_FEMF(:, CV_SKLOC), FEMT_ALL, FEMTOLD_ALL, FEMDEN_ALL, FEMDENOLD_ALL, &
                                              FEMT2_ALL, FEMT2OLD_ALL, IGOT_T_PACK, use_volume_frac_T2, 1, final_phase, CV_NODK2 )
                                        ELSE
                                            SLOC2_F(:, CV_SKLOC)    = SLOC_F(:, CV_SKLOC)
                                            SLOC2_FEMF(:, CV_SKLOC) = SLOC_FEMF(:, CV_SKLOC)
                                        ENDIF
                                    END DO
                                ENDIF ! ENDOF IF( between_elements .or. on_domain_boundary ) THEN ...
                                IF( on_domain_boundary ) THEN
                                    ! bcs:
                                    ! What type of b.c's -integer
                                    !             BCZERO=1.0-INCOME
                                    ! What type of b.c's -integer
                                    IPT=1
                                    CALL I_PACK_LOC( SELE_LOC_WIC_F_BC,WIC_T_BC_ALL( : , : , SELE ),&
                                        final_phase, IPT, IGOT_T_PACK( :,1) )
                                    CALL I_PACK_LOC( SELE_LOC_WIC_F_BC,WIC_T_BC_ALL( : , :, SELE ),&
                                        final_phase, IPT, IGOT_T_PACK( :,2) )
                                    CALL I_PACK_LOC( SELE_LOC_WIC_F_BC,WIC_D_BC_ALL( :,:, SELE ),&
                                        final_phase, IPT, IGOT_T_PACK( :,3) )
                                    CALL I_PACK_LOC( SELE_LOC_WIC_F_BC,WIC_D_BC_ALL( :,:, SELE ),&
                                        final_phase, IPT, IGOT_T_PACK( :,4) )
                                    IF(use_volume_frac_T2) THEN
                                        CALL I_PACK_LOC( SELE_LOC_WIC_F_BC,WIC_T2_BC_ALL( : , :, SELE ),&
                                            final_phase, IPT, IGOT_T_PACK( :,5) )
                                        CALL I_PACK_LOC( SELE_LOC_WIC_F_BC,WIC_T2_BC_ALL( : , : , SELE ),&
                                            final_phase, IPT, IGOT_T_PACK( :,6) )
                                    ENDIF
                                    !Sprint_to_do This PACK_LOC_ALL should be working... but it affects the memory for some tests cases
                                    ! call PACK_LOC_ALL( SELE_LOC_WIC_F_BC, WIC_T_BC_ALL(1,:,:), WIC_T_BC_ALL(1,:,:), &
                                    !   WIC_D_BC_ALL(1,:,:), WIC_D_BC_ALL(1,:,:), WIC_T2_BC_ALL(1,:,:), WIC_T2_BC_ALL(1,:,:), &
                                    !   IGOT_T_PACK, use_volume_frac_T2, start_phase, final_phase, sele )
                                    ! The b.c's values:
                                    DO CV_SKLOC=1,Mdims%cv_snloc
                                        call PACK_LOC_ALL( SLOC_SUF_F_BC( :, CV_SKLOC ), &
                                        SUF_T_BC_ALL( 1, :, : ), SUF_T_BC_ALL( 1, :, : ), SUF_D_BC_ALL( 1, :, :), SUF_D_BC_ALL( 1, :, :), &
                                        SUF_T2_BC_ALL( 1, :, :), SUF_T2_BC_ALL( 1, :, :), IGOT_T_PACK, use_volume_frac_T2, &
                                        1, final_phase, CV_SKLOC + Mdims%cv_snloc*( SELE- 1) )
                                    END DO
                                ENDIF ! IF( on_domain_boundary ) THEN
                                ! limiting VALUES*************:
                                !Sprint_to_do This PACK_LOC_ALL2 should be working... but it affects the memory for some tests cases
                                IPT_IN =1
                                IPT_OUT=1
                                CALL PACK_LOC( FUPWIND_IN( : ),  TUPWIND_MAT_ALL( :, COUNT_IN),    final_phase, IPT_IN, IGOT_T_PACK(:,1) )
                                CALL PACK_LOC( FUPWIND_OUT( : ), TUPWIND_MAT_ALL( :, COUNT_OUT),    final_phase, IPT_OUT, IGOT_T_PACK(:,1) )
                                CALL PACK_LOC( FUPWIND_IN( : ),  TOLDUPWIND_MAT_ALL( :, COUNT_IN),    final_phase, IPT_IN, IGOT_T_PACK(:,2) )
                                CALL PACK_LOC( FUPWIND_OUT( : ), TOLDUPWIND_MAT_ALL( :, COUNT_OUT),    final_phase, IPT_OUT, IGOT_T_PACK(:,2) )
                                CALL PACK_LOC( FUPWIND_IN( : ),  DENUPWIND_MAT_ALL( :, COUNT_IN),    final_phase, IPT_IN, IGOT_T_PACK(:,3) )
                                CALL PACK_LOC( FUPWIND_OUT( : ), DENUPWIND_MAT_ALL( :, COUNT_OUT),    final_phase, IPT_OUT, IGOT_T_PACK(:,3) )
                                CALL PACK_LOC( FUPWIND_IN( : ),  DENOLDUPWIND_MAT_ALL( :, COUNT_IN),    final_phase, IPT_IN, IGOT_T_PACK(:,4) )
                                CALL PACK_LOC( FUPWIND_OUT( : ), DENOLDUPWIND_MAT_ALL( :, COUNT_OUT),    final_phase, IPT_OUT, IGOT_T_PACK(:,4) )
                                IF(use_volume_frac_T2) THEN
                                    CALL PACK_LOC( FUPWIND_IN( : ),  T2UPWIND_MAT_ALL( :, COUNT_IN),    final_phase, IPT_IN, IGOT_T_PACK(:,5) )
                                    CALL PACK_LOC( FUPWIND_OUT( : ), T2UPWIND_MAT_ALL( :, COUNT_OUT),    final_phase, IPT_OUT, IGOT_T_PACK(:,5) )
                                    CALL PACK_LOC( FUPWIND_IN( : ),  T2OLDUPWIND_MAT_ALL( :, COUNT_IN),    final_phase, IPT_IN, IGOT_T_PACK(:,6) )
                                    CALL PACK_LOC( FUPWIND_OUT( : ), T2OLDUPWIND_MAT_ALL( :, COUNT_OUT),    final_phase, IPT_OUT, IGOT_T_PACK(:,6) )
                                ENDIF
                              end if

                              IF (between_elements) THEN
                                  LOC2_U = 0.
                                  LOC2_NU = 0.
                                  LOC2_NUOLD = 0.
                                  DO U_SKLOC = 1, Mdims%u_snloc
                                      U_KLOC = U_SLOC2LOC(U_SKLOC)
                                      U_KLOC2 = U_OTHER_LOC( U_KLOC )
                                      U_NODK2 = ndgln%u((ELE2-1)*Mdims%u_nloc+U_KLOC2)
                                      LOC2_U(:, :, U_KLOC) = U_ALL(:, :, U_NODK2)
                                      LOC2_NU(:, :, U_KLOC) = NU_ALL(:, :, U_NODK2)
                                      LOC2_NUOLD(:, :, U_KLOC) = NUOLD_ALL(:, :, U_NODK2)
                                  END DO
                                  DO CV_SKLOC=1,Mdims%cv_snloc
                                      CV_KLOC=CV_SLOC2LOC( CV_SKLOC )
                                      CV_KLOC2 = CV_OTHER_LOC( CV_KLOC )
                                      CV_KNOD2 = ndgln%cv((ELE2-1)*Mdims%cv_nloc+CV_KLOC2)
                                      LOC2_FEMT(:, CV_KLOC) = FEMT_ALL(:, CV_KNOD2)
                                      LOC2_FEMTOLD(:, CV_KLOC) = FEMTOLD_ALL(:, CV_KNOD2)
                                      IF (use_volume_frac_T2) THEN
                                          LOC2_FEMT2(:, CV_KLOC) = FEMT2_ALL(:, CV_KNOD2)
                                          LOC2_FEMT2OLD(:, CV_KLOC) = FEMT2OLD_ALL(:, CV_KNOD2)
                                      END IF
                                  END DO
                              END IF ! ENDOF IF (between_elements) THEN
                              IF ( on_domain_boundary ) THEN
                                  DO U_SKLOC = 1, Mdims%u_snloc
                                      U_KLOC = U_SLOC2LOC( U_SKLOC )
                                      U_NODK = ndgln%u(( ELE - 1 ) * Mdims%u_nloc + U_KLOC )
                                      U_SNODK = ( SELE - 1 ) * Mdims%u_snloc + U_SKLOC
                                      SLOC_NU(:, :, U_SKLOC) = NU_ALL(:, 1:final_phase, U_NODK)
                                      SLOC_NUOLD(:, :, U_SKLOC) = NUOLD_ALL(:, 1:final_phase, U_NODK)
                                  END DO
                              END IF
                              !------------------
                              If_GOT_DIFFUS2: IF ( GOT_DIFFUS ) THEN
                                  ! This sub caculates the effective diffusion
                                  ! coefficient DIFF_COEF_DIVDX, DIFF_COEFOLD_DIVDX
                                  AUX_T  =T_ALL(1:final_phase, CV_NODJ)
                                  AUX2_T = TOLD_ALL(1:final_phase, CV_NODJ)
                                  LOC_WIC_T_BC_ALL=0
                                  !           IF(SELE.NE.0) THEN
                                  IF(on_domain_boundary) THEN
                                      DO IPHASE=1,final_phase
                                          LOC_WIC_T_BC_ALL(IPHASE)=WIC_T_BC_ALL(1, IPHASE, SELE)
                                          IF(LOC_WIC_T_BC_ALL(IPHASE)==WIC_T_BC_DIRICHLET) THEN
                                              AUX_T( IPHASE ) = SUF_T_BC_ALL( 1, IPHASE, CV_SILOC + Mdims%cv_snloc*( SELE- 1) )
                                              AUX2_T( IPHASE )=SUF_T_BC_ALL( 1, IPHASE, CV_SILOC + Mdims%cv_snloc*( SELE- 1) )
                                          ENDIF
                                      END DO
                                  ENDIF
                                  CALL DIFFUS_CAL_COEFF( DIFF_COEF_DIVDX, DIFF_COEFOLD_DIVDX,  &
                                      Mdims%cv_nloc, Mdims%mat_nloc, final_phase, ndgln%mat, &
                                      CV_funs%scvfen, CV_funs%scvfen, GI, Mdims%ndim, TDIFFUSION, &
                                      HDC, &
                                      AUX_T, LOC_T_I, &
                                      AUX2_T, LOC_TOLD_I, &
                                      ELE, ELE2, CVNORMX_ALL( :, GI ), &
                                      DTX_ELE_ALL(:,:,:,ELE), DTOLDX_ELE_ALL(:,:,:,ELE),  DTX_ELE_ALL(:,:,:,MAX(1,ELE2)), DTOLDX_ELE_ALL(:,:,:,MAX(ELE2,1)), &
                                      LOC_WIC_T_BC_ALL, CV_OTHER_LOC, MAT_OTHER_LOC, Mdims%cv_snloc, CV_SLOC2LOC, &
                                      on_domain_boundary, between_elements,has_anisotropic_diffusivity )
                              ELSE
                                  DIFF_COEF_DIVDX = 0.0
                                  DIFF_COEFOLD_DIVDX = 0.0
                              END IF If_GOT_DIFFUS2
                              NFACE_ITS = 1
                              FACE_ITS = 1
                              ! Calculate NDOTQ and INCOME on the CV boundary at quadrature pt GI.
                              !Calling the functions directly instead inside a wrapper saves a around a 5%
                              IF( GOT_T2 ) THEN
                                  IF( is_porous_media ) THEN
                                      CALL GET_INT_VEL_POROUS_VEL( NDOTQNEW, NDOTQOLD, INCOMEOLD, &
                                          LOC_T2OLD_J, LOC_FEMT2OLD, &
                                          LOC_NUOLD, LOC2_NUOLD, SLOC_NUOLD, &
                                          UGI_COEF_ELE_ALL(:,1:final_phase,:), UGI_COEF_ELE2_ALL(:,1:final_phase,:), &
                                          upwnd%adv_coef(1,1,1:final_phase, MAT_NODI), upwnd%adv_coef_grad(1,1,1:final_phase, MAT_NODI), &
                                          upwnd%adv_coef(1,1,1:final_phase, MAT_NODJ), upwnd%adv_coef_grad(1,1,1:final_phase, MAT_NODJ), &
                                          upwnd%inv_adv_coef(1,1,1:final_phase,MAT_NODI), upwnd%inv_adv_coef(1,1,1:final_phase,MAT_NODJ), &
                                          NUOLDGI_ALL, MASS_CV(CV_NODI), MASS_CV(CV_NODJ), &
                                          T2OLDUPWIND_MAT_ALL( :, COUNT_IN), T2OLDUPWIND_MAT_ALL( :, COUNT_OUT), &
                                          .false.)
                                      CALL GET_INT_VEL_POROUS_VEL( NDOTQNEW, NDOTQ, INCOME, &
                                          LOC_T2_J, LOC_FEMT2, &
                                          LOC_NU, LOC2_NU, SLOC_NU, &
                                          UGI_COEF_ELE_ALL, UGI_COEF_ELE2_ALL, &
                                          upwnd%adv_coef(1,1,1:final_phase, MAT_NODI), upwnd%adv_coef_grad(1,1,1:final_phase, MAT_NODI), &
                                          upwnd%adv_coef(1,1,1:final_phase, MAT_NODJ), upwnd%adv_coef_grad(1,1,1:final_phase, MAT_NODJ), &
                                          upwnd%inv_adv_coef(1,1,1:final_phase,MAT_NODI), upwnd%inv_adv_coef(1,1,1:final_phase,MAT_NODJ), &
                                          NUGI_ALL, MASS_CV(CV_NODI), MASS_CV(CV_NODJ), &
                                          T2UPWIND_MAT_ALL( :, COUNT_IN), T2UPWIND_MAT_ALL( :, COUNT_OUT), &
                                          .true.)
                                  else
                                      call GET_INT_VEL_ORIG_NEW( NDOTQNEW, NDOTQOLD, INCOMEOLD, &
                                          LOC_T2OLD_I, LOC_T2OLD_J, LOC_DENOLD_I, LOC_DENOLD_J, &
                                          LOC_NUOLD, LOC2_NUOLD, NUOLDGI_ALL, &
                                          UGI_COEF_ELE_ALL, UGI_COEF_ELE2_ALL, .false. )
                                      call GET_INT_VEL_ORIG_NEW( NDOTQNEW, NDOTQ, INCOME, &
                                          LOC_T2_I, LOC_T2_J, LOC_DEN_I, LOC_DEN_J, &
                                          LOC_NU, LOC2_NU, NUGI_ALL, &
                                          UGI_COEF_ELE_ALL, UGI_COEF_ELE2_ALL, .true. )
                                  end if
                              ELSE
                                  IF( is_porous_media ) THEN
                                      CALL GET_INT_VEL_POROUS_VEL( NDOTQNEW, NDOTQOLD, INCOMEOLD, &
                                          LOC_TOLD_J, LOC_FEMTOLD, &
                                          LOC_NUOLD, LOC2_NUOLD, SLOC_NUOLD, &
                                          UGI_COEF_ELE_ALL, UGI_COEF_ELE2_ALL, &
                                          upwnd%adv_coef(1,1,1:final_phase, MAT_NODI), upwnd%adv_coef_grad(1,1,1:final_phase, MAT_NODI), &
                                          upwnd%adv_coef(1,1,1:final_phase, MAT_NODJ), upwnd%adv_coef_grad(1,1,1:final_phase, MAT_NODJ), &
                                          upwnd%inv_adv_coef(1,1,1:final_phase,MAT_NODI), upwnd%inv_adv_coef(1,1,1:final_phase,MAT_NODJ), &
                                          NUOLDGI_ALL, MASS_CV(CV_NODI), MASS_CV(CV_NODJ), &
                                          TOLDUPWIND_MAT_ALL( :, COUNT_IN), TOLDUPWIND_MAT_ALL( :, COUNT_OUT), &
                                          .false.)!Sprint_to_do store for a time-level old values?? Would halve the cost of flux calculation...
                                      CALL GET_INT_VEL_POROUS_VEL( NDOTQNEW, NDOTQ, INCOME, &
                                          LOC_T_J, LOC_FEMT, &
                                          LOC_NU, LOC2_NU, SLOC_NU, &
                                          UGI_COEF_ELE_ALL, UGI_COEF_ELE2_ALL, &
                                          upwnd%adv_coef(1,1,1:final_phase, MAT_NODI), upwnd%adv_coef_grad(1,1,1:final_phase, MAT_NODI), &
                                          upwnd%adv_coef(1,1,1:final_phase, MAT_NODJ), upwnd%adv_coef_grad(1,1,1:final_phase, MAT_NODJ), &
                                          upwnd%inv_adv_coef(1,1,1:final_phase,MAT_NODI), upwnd%inv_adv_coef(1,1,1:final_phase,MAT_NODJ), &
                                          NUGI_ALL, MASS_CV(CV_NODI), MASS_CV(CV_NODJ), &
                                          TUPWIND_MAT_ALL( :, COUNT_IN), TUPWIND_MAT_ALL( :, COUNT_OUT), &
                                          .true.)
                                  else
                                      call GET_INT_VEL_ORIG_NEW( NDOTQNEW, NDOTQOLD, INCOMEOLD, &
                                          LOC_TOLD_I, LOC_TOLD_J, LOC_DENOLD_I, LOC_DENOLD_J, &
                                          LOC_NUOLD, LOC2_NUOLD, NUOLDGI_ALL, &
                                          UGI_COEF_ELE_ALL, UGI_COEF_ELE2_ALL, .false. )
                                      call GET_INT_VEL_ORIG_NEW( NDOTQNEW, NDOTQ, INCOME, &
                                          LOC_T_I, LOC_T_J, LOC_DEN_I, LOC_DEN_J, &
                                          LOC_NU, LOC2_NU, NUGI_ALL, UGI_COEF_ELE_ALL, UGI_COEF_ELE2_ALL, .true. )
                                  end if
                              ENDIF
                              !Calculate the courant number for porous media
                              !SPRINT_TO_DO Currently if temperature/Concentration multiphase we are doing this more than once...
                              if (present(Courant_number) .and. is_porous_media.and. .not. on_domain_boundary) then
                                  !ndotq = velocity * normal                     !In the wells the flow is too fast and makes this misleading
                                  Courant_number(1) = max(Courant_number(1), abs ( dt * maxval(ndotq(1:final_phase)) / (VOLFRA_PORE( 1, ELE ) * hdc)))
                                  !and the shock-front Courant number
                                  if (shock_front_in_ele(ele, Mdims, T_ALL, ndgln, Imble_frac(:, CV_INOD))) then
                                      !ndotq = velocity * normal
                                      Courant_number(2) = max(Courant_number(2), abs ( dt * maxval(ndotq(1:final_phase)) / (VOLFRA_PORE( 1, ELE ) * hdc)))
                                  end if
                              end if
                              If_GOT_CAPDIFFUS: IF ( VAD_activated ) THEN
                                  IF(SELE == 0) THEN
                                      CAP_DIFF_COEF_DIVDX = 0.
                                      if (is_porous_media) then
                                        !Project permeability at the GI point
                                        auxR = dot_product(CVNORMX_ALL(:, GI), matmul(perm%val(:,:,ele),CVNORMX_ALL(:, GI) ))
                                        do iphase =1, final_phase
                                            rsum_nodi(iphase) = upwnd%inv_adv_coef(1,1,iphase,MAT_NODI)*auxR
                                        end do
                                        if (between_elements) auxR = dot_product(CVNORMX_ALL(:, GI), matmul(perm%val(:,:,ele2),CVNORMX_ALL(:, GI) ))
                                        do iphase =1, final_phase
                                            rsum_nodj(iphase) = upwnd%inv_adv_coef(1,1,iphase,MAT_NODJ)*auxR
                                        end do
                                        CAP_DIFF_COEF_DIVDX = (CAP_DIFFUSION( :, MAT_NODI )&
                                            * rsum_nodi*(1.-INCOME) +&
                                            CAP_DIFFUSION( :, MAT_NODJ ) * rsum_nodj * INCOME) /HDC
                                      else
                                        CAP_DIFF_COEF_DIVDX = (CAP_DIFFUSION( :, MAT_NODI )&
                                        * (1.-INCOME) +CAP_DIFFUSION( :, MAT_NODJ ) * INCOME) /HDC
                                      end if
                                  ELSE
                                      CAP_DIFF_COEF_DIVDX = 0.0
                                  ENDIF
                                  !Used normalised flux to disable/enable VAD for certain directions
                                  if (flux_limited_vad) CAP_DIFF_COEF_DIVDX(phase_with_pc) = &
                                    CAP_DIFF_COEF_DIVDX(phase_with_pc) * abs(dot_product(NUGI_ALL(:,phase_with_pc),&
                                      CVNORMX_ALL(:, GI))/sqrt(sum(NUGI_ALL(:,phase_with_pc)**2.) + 1e-16))
                                  !Distribute the capillary coefficient over the phases to ensure mass conservation
                                  !This is very important as it allows to use the over-relaxation parameter safely
                                  !and reduce the cost of using capillary pressure in several orders of magnitude
                                  do iphase =1, final_phase
                                    if (iphase == phase_with_pc) then
                                        CAP_DIFF_COEF_DIVDX(1:final_phase) =  CAP_DIFF_COEF_DIVDX(phase_with_pc)/Mdims%n_in_pres
                                    else!VAD is actually divided by wetting density so we need to adjust that when doing the other phases
                                        CAP_DIFF_COEF_DIVDX(1:final_phase) =  CAP_DIFF_COEF_DIVDX(phase_with_pc)/Mdims%n_in_pres&
                                            * Density%val(1,iphase,CV_NODI)/Density%val(1,phase_with_pc,CV_NODI)
                                    end if
                                  end do
                              ELSE
                                  CAP_DIFF_COEF_DIVDX = 0.0
                              END IF If_GOT_CAPDIFFUS

                              !================= ESTIMATE THE FACE VALUE OF THE SUB-CV ===============
                              ! Calculate T and DEN on the CV face at quadrature point GI.

                              ! Only when cvdispot>=8. See/Find [INTRO_NX_ALL] above.
                              if (NFIELD>0 ) THEN
                                IF( DOWNWIND_EXTRAP_INDIVIDUAL( NFIELD ) ) THEN
                                    call DETNLXR_INVJAC( ELE, X_ALL, ndgln%x, FE_funs%scvfeweigh, FE_funs%scvfen, FE_funs%scvfenlx_all, FSdevFuns)
                                END IF
                              ENDIF
                              IF(.not. upwind_face_values) THEN
                                call PACK_LOC_ALL( F_INCOME, INCOME, &
                                    INCOMEOLD, INCOME, INCOMEOLD, & !Tracer, density and T2
                                    INCOME, INCOMEOLD, IGOT_T_PACK, use_volume_frac_T2, final_phase )

                                call PACK_LOC_ALL( F_NDOTQ, NDOTQ, &
                                    NDOTQOLD, NDOTQ, NDOTQOLD, & !Tracer, density and T2
                                    NDOTQ, NDOTQOLD, IGOT_T_PACK, use_volume_frac_T2, final_phase )
                                  CALL GET_INT_T_DEN_new( LIMF )
                              ENDIF

                              IF(APPLY_ENO .and. .not. upwind_face_values) THEN
                                  ! Calculate DETWEI, RA, NX, NY, NZ for element ELE
                                  call DETNLXR_INVJAC( ELE, X_ALL, ndgln%x, CV_funs%scvfeweigh, CV_funs%scvfen, CV_funs%scvfenlx_all, SdevFuns)
                                  ! Apply a simple ENO scheme to T,TOLD only which is not bounded but gets rid of most of the osillations.
                                  ! Put the results in LIMF.
                                  CALL APPLY_ENO_2_T(LIMF, T_ALL,TOLD_ALL, FEMT_ALL,FEMTOLD_ALL, INCOME,INCOMEOLD, IGOT_T_PACK, &
                                      CV_NODI, CV_NODJ, X_NODI, X_NODJ, CV_ILOC, CV_JLOC, &
                                      ELE, Mdims%cv_nonods, Mdims%ndim, final_phase,  &
                                      Mdims%cv_nloc,Mdims%totele, ndgln%x, ndgln%cv,  &
                                      X_ALL,Mmat%FACE_ELE,CV_GIdims%nface,BETWEEN_ELEMENTS, CV_funs%scvfen, SdevFuns%NX_ALL, GI, SdevFuns%INV_JAC, &
                                      NUGI_ALL, on_domain_boundary )
                              ENDIF

                              ! it does not matter about bcs for FVT below as its zero'ed out in the eqns:
                              FVT=LOC_T_I*(1.0-INCOME) + LOC_T_J*INCOME

                              if (.not. upwind_face_values) then
                                CALL UNPACK_LOC_ALL( LIMF, LIMT, LIMTOLD, LIMD, LIMDOLD, LIMT2, LIMT2OLD,&
                                            IGOT_T_PACK, IGOT_T_CONST, IGOT_T_CONST_VALUE, use_volume_frac_T2, final_phase)
                              else !Use upwinding to obtaing the values
                                IF ( on_domain_boundary ) THEN
                                    !tracer
                                  do iphase = 1, final_phase
                                    if ( WIC_T_BC_ALL( 1,iphase, SELE ) /= WIC_T_BC_DIRICHLET )then
                                        LIMT(iphase) = LOC_T_I(iphase)
                                        LIMTOLD(iphase) = LOC_TOLD_I(iphase)
                                    ELSE
                                        LIMT(iphase) = LOC_T_I(iphase) * (1.0-INCOME(iphase)) + INCOME(iphase)* SUF_T_BC_ALL( 1, iphase, CV_SILOC + Mdims%cv_snloc*( SELE- 1) )
                                        LIMTOLD(iphase) = LOC_TOLD_I(iphase) * (1.0-INCOMEOLD(iphase)) + INCOMEOLD(iphase)* SUF_T_BC_ALL( 1, iphase, CV_SILOC + Mdims%cv_snloc*( SELE- 1) )
                                    END if
                                      !Density
                                    if ( WIC_D_BC_ALL( 1, iphase, SELE ) /= WIC_D_BC_DIRICHLET ) then
                                      LIMD(iphase) = LOC_DEN_I(iphase)
                                      LIMDOLD(iphase) = LOC_DENOLD_I(iphase)
                                    ELSE
                                      bc_den = SUF_D_BC_ALL( 1, iphase, CV_SILOC + Mdims%cv_snloc*( SELE- 1) )
                                      bc_denold = bc_den
                                      if ( thermal ) then
                                          if ( abs( density%val( 1, iphase, CV_NODI ) ) > RM8 ) then
                                              bc_den = bc_den * LOC_DEN_I(iphase) / density%val( 1, iphase, CV_NODI )
                                              bc_denold = bc_denold * LOC_DENOLD_I(iphase) / density%val( 1, iphase, CV_NODI )
                                          end if
                                      end if
                                      LIMD(iphase) = LOC_DEN_I(iphase) * (1.0-INCOME(iphase)) + INCOME(iphase)* bc_den
                                      LIMDOLD(iphase) = LOC_DENOLD_I(iphase) * (1.0-INCOMEOLD(iphase)) + &
                                          INCOMEOLD(iphase)* bc_denold
                                    END if
                                    !Saturation
                                    if (use_volume_frac_T2) then
                                      if ( WIC_T2_BC_ALL( 1, iphase, SELE ) /= WIC_T_BC_DIRICHLET ) then
                                        LIMT2(iphase) = LOC_T2_I(iphase)
                                        LIMT2OLD(iphase) = LOC_T2OLD_I(iphase)
                                      ELSE
                                        LIMT2(iphase) = LOC_T2_I(iphase) * (1.0-INCOME(iphase)) + INCOME(iphase)* SUF_T2_BC_ALL( 1, iphase, CV_SILOC + Mdims%cv_snloc*( SELE- 1) )
                                        LIMT2OLD (iphase)= LOC_T2OLD_I(iphase) * (1.0-INCOMEOLD(iphase)) + INCOMEOLD(iphase)* SUF_T2_BC_ALL( 1, iphase, CV_SILOC + Mdims%cv_snloc*( SELE- 1) )
                                      END if
                                    end if
                                  end do
                                else
                                  LIMT=LOC_T_I*(1.0-INCOME) + LOC_T_J*INCOME
                                  LIMTOLD=LOC_TOLD_I*(1.0-INCOMEOLD) + LOC_TOLD_J*INCOMEOLD
                                  LIMD=LOC_DEN_I*(1.0-INCOME) + LOC_DEN_J*INCOME
                                  LIMDOLD=LOC_DENOLD_I*(1.0-INCOMEOLD) + LOC_DENOLD_J * INCOMEOLD
                                  if (use_volume_frac_T2) then
                                    LIMT2=LOC_T2_I*(1.0-INCOME) + LOC_T2_J*INCOME
                                    LIMT2OLD=LOC_T2OLD_I*(1.0-INCOMEOLD) + LOC_T2OLD_J*INCOMEOLD
                                  end if
                                end if
                              end if

                              ! constraint needed for porous media stable flow solution
                              ! if (BETWEEN_ELEMENTS) then!SPRINT_TO_DO REMOVEME
                              !     call sum_saturation_to_unity(mdims%nphase, Imble_frac, LIMT)
                              !     call sum_saturation_to_unity(mdims%nphase, Imble_frac, LIMTOLD)
                              ! endif

                              pipe_face = .false.
                              if ( clamp_pipe_theta .and. ( .not. on_domain_boundary ) ) then
                                  pipe_face = pipes_aux%MASS_PIPE(CV_NODI) > 0.0 .or. pipes_aux%MASS_PIPE(CV_NODJ) > 0.0
                              end if
                              if ( pipe_face ) then
                                  LIMT = LOC_T_I*(1.0-INCOME) + LOC_T_J*INCOME
                                  LIMTOLD = LOC_TOLD_I*(1.0-INCOMEOLD) + LOC_TOLD_J*INCOMEOLD
                              end if
                              if ( cfs_store .or. ( cfs_reuse .and. conservative_advection .and. ( ( .not. THERMAL ) .or. cfs_th ) .and. cfs_den_ok ) ) then
                                  if ( GLOBAL_FACE >= 1 .and. GLOBAL_FACE <= size( cty_face_side, 2 ) .and. size( cty_face_side, 3 ) >= 5 ) then
                                      if ( cfs_store ) then
                                          cty_face_side( 1:final_phase, GLOBAL_FACE, 4 ) = LIMD( 1:final_phase )
                                          cty_face_side( 1:final_phase, GLOBAL_FACE, 5 ) = LIMDOLD( 1:final_phase )
                                      else if ( all( cty_face_side( 1:final_phase, GLOBAL_FACE, 4:5 ) == cty_face_side( 1:final_phase, GLOBAL_FACE, 4:5 ) ) &
                                          .and. minval( cty_face_side( 1:final_phase, GLOBAL_FACE, 4:5 ) ) > 0.0 &
                                          .and. maxval( cty_face_side( 1:final_phase, GLOBAL_FACE, 4:5 ) ) < huge( 1.0 ) ) then
                                          LIMD( 1:final_phase ) = cty_face_side( 1:final_phase, GLOBAL_FACE, 4 )
                                          LIMDOLD( 1:final_phase ) = cty_face_side( 1:final_phase, GLOBAL_FACE, 5 )
                                          if ( cfs_th ) then
                                              if ( cfs_th_const ) then
                                                  cfs_cpf( 1:final_phase ) = cfs_cpc( 1:final_phase )
                                                  cfs_cpfo( 1:final_phase ) = cfs_cpc( 1:final_phase )
                                              else if ( on_domain_boundary ) then
                                                  cfs_cpf( 1:final_phase ) = cfs_cpn( 1:final_phase, CV_NODI )
                                                  cfs_cpfo( 1:final_phase ) = cfs_cpo( 1:final_phase, CV_NODI )
                                              else
                                                  cfs_cpf( 1:final_phase ) = cfs_cpn( 1:final_phase, CV_NODI ) * ( 1.0 - INCOME( 1:final_phase ) ) &
                                                      + cfs_cpn( 1:final_phase, CV_NODJ ) * INCOME( 1:final_phase )
                                                  cfs_cpfo( 1:final_phase ) = cfs_cpo( 1:final_phase, CV_NODI ) * ( 1.0 - INCOMEOLD( 1:final_phase ) ) &
                                                      + cfs_cpo( 1:final_phase, CV_NODJ ) * INCOMEOLD( 1:final_phase )
                                              end if
                                              LIMD( 1:final_phase ) = LIMD( 1:final_phase ) * cfs_cpf( 1:final_phase )
                                              LIMDOLD( 1:final_phase ) = LIMDOLD( 1:final_phase ) * cfs_cpfo( 1:final_phase )
                                          end if
                                      end if
                                  end if
                              end if
                              LIMDT=LIMD*LIMT
                              LIMDTOLD=LIMDOLD*LIMTOLD
                              ! LIMDTT2=LIMD*LIMT*LIMT2
                              ! LIMDTT2OLD=LIMDOLD*LIMTOLD*LIMT2OLD

                              ! Make allowances for no matrix stencil operating from outside the boundary.
                              BCZERO=1.0
                              IF( on_domain_boundary ) BCZERO=1.0-INCOME
                              ! Define face value of theta
                              IF ( GOT_T2 ) THEN
                                  call FACE_THETA_MANY( FTHETA, ( CV_DISOPT>=8 ), &
                                      LOC_T_J * LOC_DEN_J * LOC_T2_J, &
                                      LOC_T_I * LOC_DEN_I * LOC_T2_I, &
                                      LOC_TOLD_J * LOC_DENOLD_J * LOC_T2OLD_J, &
                                      LOC_TOLD_I * LOC_DENOLD_I * LOC_T2OLD_I )
                              ELSE
                                  call FACE_THETA_MANY( FTHETA, ( CV_DISOPT>=8 ), &
                                      LOC_T_J * LOC_DEN_J, &
                                      LOC_T_I * LOC_DEN_I, &
                                      LOC_TOLD_J * LOC_DENOLD_J, &
                                      LOC_TOLD_I * LOC_DENOLD_I  )
                              END IF
                              if ( cfs_store .or. ( cfs_reuse .and. conservative_advection ) ) then
                                  if ( GLOBAL_FACE >= 1 .and. GLOBAL_FACE <= size( cty_face_side, 2 ) ) then
                                      if ( cfs_store ) then
                                          cty_face_side( 1:final_phase, GLOBAL_FACE, 3 ) = FTHETA( 1:final_phase )
                                      else
                                          FTHETA( 1:final_phase ) = cty_face_side( 1:final_phase, GLOBAL_FACE, 3 )
                                      end if
                                  end if
                              end if
                              ! adjust the value of FTHETA for use with velocity only so we can use FTHETA=0.0 for voln frac.
                              ! THETA_VEL_HAT=0.0 does not change NDOTQOLD, THETA_VEL_HAT=1.0 sets NDOTQOLD=NDOTQNEW.
                              ! If THETA_VEL_HAT<0.0 then automatically choose THETA_VEL to be as close to THETA_VEL_HAT (e.g.=0) as possible.
                              ! This determins how implicit velocity is in the cty eqn.
                              ! This determins how implicit velocity is in the cty eqn.
                              THETA_VEL=THETA_VEL_HAT
                              IF(THETA_VEL_HAT<0.0) THEN
                                  DO IPHASE=1,final_phase
                                      IF(FTHETA(IPHASE)>=0.5) THEN
                                          THETA_VEL(IPHASE) = ABS(THETA_VEL_HAT)
                                      ELSE
                                          THETA_VEL(IPHASE) = MAX( (0.5-FTHETA(IPHASE))/(1.0-FTHETA(IPHASE)),  ABS(THETA_VEL_HAT))
                                      ENDIF
                                  END DO
                              ENDIF
                              if ( post_adapt_new_flux ) THETA_VEL = 1.0
                              NDOTQOLD = THETA_VEL*NDOTQ + (1.0-THETA_VEL)*NDOTQOLD
                              FTHETA_T2 = FTHETA * LIMT2
                              ONE_M_FTHETA_T2OLD = (1.0-FTHETA) * LIMT2OLD
                              FTHETA_T2_J = FTHETA_T2!FTHETA * LIMT2
                              ONE_M_FTHETA_T2OLD_J = ONE_M_FTHETA_T2OLD!(1.0-FTHETA) * LIMT2OLD
                              IF(logical_igot_theta_flux) THEN
                                  IF ( GET_THETA_FLUX ) THEN
                                      THETA_FLUX( :, GLOBAL_FACE ) = FTHETA * LIMDT / LOC_DEN_I
                                      ONE_M_THETA_FLUX( :, GLOBAL_FACE ) = (1.0-FTHETA) * LIMDTOLD / LOC_DEN_I
                                      if(integrate_other_side) then ! for the flux on the other side of the CV face...
                                          THETA_FLUX_J( :, GLOBAL_FACE ) = FTHETA * LIMDT / LOC_DEN_J
                                          ONE_M_THETA_FLUX_J( :, GLOBAL_FACE ) = (1.0-FTHETA) * LIMDTOLD / LOC_DEN_J
                                      endif
                                  END IF
                                  IF ( USE_THETA_FLUX ) THEN
                                      FTHETA_T2 = THETA_FLUX( :, GLOBAL_FACE )
                                      ONE_M_FTHETA_T2OLD = ONE_M_THETA_FLUX( :, GLOBAL_FACE )
                                      if(integrate_other_side) then ! for the flux on the other side of the CV face...
                                          FTHETA_T2_J = THETA_FLUX_J( :, GLOBAL_FACE )
                                          ONE_M_FTHETA_T2OLD_J = ONE_M_THETA_FLUX_J( :, GLOBAL_FACE )
                                      endif
                                  END IF
                              END IF
                              if ( pipe_face ) then
                                  FTHETA_T2 = LIMT2
                                  ONE_M_FTHETA_T2OLD = 0.0
                                  FTHETA_T2_J = LIMT2
                                  ONE_M_FTHETA_T2OLD_J = 0.0
                              end if
                              !====================== ACV AND RHS ASSEMBLY ===================
                              Conditional_GETCT2: IF ( GETCT ) THEN ! Obtain the CV discretised Mmat%CT eqations plus RHS
                                  IF ( got_free_surf ) THEN
                                      IF ( on_domain_boundary ) THEN
                                          IF ( .not.FEM_continuity_equation ) THEN
                                              IF ( WIC_P_BC_ALL( 1,1,SELE ) == WIC_P_BC_FREE ) THEN ! on the free surface...
                                                  DO P_JLOC = 1, Mdims%cv_nloc
                                                      P_JNOD = ndgln%cv( (ELE-1)*Mdims%cv_nloc + P_JLOC )
                                                      ! Use the same sparcity as the MN matrix...
                                                      COUNT_SUF = 0
                                                      DO COUNT = Mspars%CMC%fin( CV_NODI ), Mspars%CMC%fin( CV_NODI + 1 ) - 1
                                                          IF ( Mspars%CMC%col( COUNT ) == P_JNOD ) THEN
                                                              COUNT_SUF = COUNT
                                                              EXIT
                                                          END IF
                                                      END DO
                                                      MM_GRAVTY = CVNORMX_ALL( 3, GI ) * CV_funs%scvfen( P_JLOC, GI ) * SdevFuns%DETWEI(GI) / ( DT**2 * GRAVTY )
                                                      MASS_SUF( COUNT_SUF ) = MASS_SUF( COUNT_SUF ) + MM_GRAVTY
                                                  END DO
                                              END IF
                                          END IF
                                      END IF
                                  END IF
                                  ct_rhs_phase_cv_nodi=0.0; ct_rhs_phase_cv_nodj=0.0

                                  CALL PUT_IN_CT_RHS(GET_C_IN_CV_ADVDIF_AND_CALC_C_CV, ct_rhs_phase_cv_nodi, ct_rhs_phase_cv_nodj, &
                                      final_phase, Mdims, CV_funs, ndgln, Mmat, GI,  &
                                      between_elements, on_domain_boundary, ELE, ELE2, SELE, MASS_ELE, &
                                      JCOUNT_KLOC, JCOUNT_KLOC2, ICOUNT_KLOC, ICOUNT_KLOC2, C_JCOUNT_KLOC, C_JCOUNT_KLOC2, C_ICOUNT_KLOC, C_ICOUNT_KLOC2, U_OTHER_LOC,  U_SLOC2LOC, CV_SLOC2LOC, &
                                      SdevFuns%DETWEI, CVNORMX_ALL, DEN_ALL(1:final_phase,:), CV_NODI, CV_NODJ, &
                                      WIC_U_BC_ALL, WIC_P_BC_ALL, pressure_BCs%val, &
                                      UGI_COEF_ELE_ALL, UGI_COEF_ELE2_ALL,  &
                                      NDOTQNEW, NDOTQOLD, LIMDT, LIMDTOLD, &
                                      FTHETA_T2, ONE_M_FTHETA_T2OLD, FTHETA_T2_J, ONE_M_FTHETA_T2OLD_J, integrate_other_side_and_not_boundary, &
                                      loc_u, THETA_VEL, &
                                      rdum_ndim_nphase_1, rdum_nphase_1, rdum_nphase_2, rdum_nphase_3, X_ALL, SUF_D_BC_ALL, gravty)

                                  !Only for ipres = 1
                                  call addto(Mmat%CT_RHS,1,cv_nodi,sum(ct_rhs_phase_cv_nodi))
                                  if ( integrate_other_side_and_not_boundary ) then
                                      call addto(Mmat%CT_RHS,1,cv_nodj,sum(ct_rhs_phase_cv_nodj))
                                  end if

                              ENDIF Conditional_GETCT2

                              Conditional_GETCV_DISC: IF ( GETCV_DISC ) THEN
                                  ! Obtain the CV discretised advection/diffusion equations
                                  IF( on_domain_boundary ) then
                                      where ( WIC_T_BC_ALL(1,:,SELE) == WIC_T_BC_ROBIN )
                                          !Robin 1 contains the value of the field outside the domain times the coefficient.
                                          !This is also used for Neumann to impose a fixed flux
                                          ROBIN1 = SUF_T_BC_ROB1_ALL(1,1:final_phase, CV_SILOC+Mdims%cv_snloc*(sele-1))
                                          ROBIN2 = SUF_T_BC_ROB2_ALL(1,1:final_phase, CV_SILOC+Mdims%cv_snloc*(sele-1))
                                    else where
                                        ROBIN1=0.0; ROBIN2=0.0
                                      end where
                                  END IF
                                  LOC_CV_RHS_I=0.0; LOC_MAT_II =0.
                                  LOC_CV_RHS_J=0.0; LOC_MAT_JJ =0.
                                  LOC_MAT_IJ = 0.0; LOC_MAT_JI =0.
                                  IF ( GETMAT ) THEN
                                      ! - Calculate the integration of the limited, high-order flux over a face
                                      ! Conservative discretisation. The matrix (PIVOT ON LOW ORDER SOLN)
                                      IF ( on_domain_boundary) THEN
                                        if (GOT_DIFFUS) then
                                          DO IPHASE=1,final_phase
                                              IF(WIC_T_BC_ALL(1,iphase,sele) == WIC_T_BC_DIRICHLET) THEN
                                                  LOC_CV_RHS_I( IPHASE ) =  LOC_CV_RHS_I( IPHASE ) &
                                                      + FTHETA_T2(IPHASE) * SdevFuns%DETWEI( GI ) * DIFF_COEF_DIVDX(IPHASE) &
                                                      * SUF_T_BC_ALL( 1, IPHASE, CV_SILOC + Mdims%cv_snloc*( SELE- 1))
                                                  IF(GET_GTHETA) THEN
                                                      THETA_GDIFF( IPHASE, CV_NODI ) =  THETA_GDIFF( IPHASE, CV_NODI ) &
                                                          + FTHETA_T2(IPHASE) * SdevFuns%DETWEI( GI ) * DIFF_COEF_DIVDX(IPHASE) &
                                                          * SUF_T_BC_ALL( 1, IPHASE, CV_SILOC + Mdims%cv_snloc*( SELE- 1) )
                                                  END IF
                                              END IF
                                          END DO
                                        end if
                                      ELSE
                                        !Assemble off-diagonal cv_nodi-cv_nodj
                                        LOC_MAT_IJ = LOC_MAT_IJ + FTHETA_T2 * SdevFuns%DETWEI( GI ) * NDOTQNEW * INCOME * LIMD! Advection
                                        if (GOT_DIFFUS) LOC_MAT_IJ = LOC_MAT_IJ - FTHETA_T2 * SdevFuns%DETWEI( GI ) * DIFF_COEF_DIVDX
                                        if (VAD_activated .and. .not. ( pipe_face .and. vad_pipe_gate )) &
                                          LOC_MAT_IJ = LOC_MAT_IJ - LIMT2 * SdevFuns%DETWEI( GI ) * CAP_DIFF_COEF_DIVDX
                                        !Assemble off-diagonal cv_nodj-cv_nodi, integrate the other CV side contribution (the sign is changed)...
                                        if(integrate_other_side_and_not_boundary) then
                                          LOC_MAT_JI = LOC_MAT_JI - FTHETA_T2_J * SdevFuns%DETWEI( GI ) * NDOTQNEW * (1. - INCOME) * LIMD! Advection
                                          if (GOT_DIFFUS) LOC_MAT_JI = LOC_MAT_JI - FTHETA_T2 * SdevFuns%DETWEI( GI ) * DIFF_COEF_DIVDX
                                          if (VAD_activated .and. .not. ( pipe_face .and. vad_pipe_gate )) &
                                          LOC_MAT_JI = LOC_MAT_JI - LIMT2 * SdevFuns%DETWEI( GI ) * CAP_DIFF_COEF_DIVDX
                                        end if

                                          IF ( GET_GTHETA ) THEN
                                              THETA_GDIFF( :, CV_NODI ) =  THETA_GDIFF( :, CV_NODI ) &
                                                  + FTHETA_T2 * SdevFuns%DETWEI( GI ) * DIFF_COEF_DIVDX * LOC_T_J ! Diffusion contribution
                                              ! integrate the other CV side contribution (the sign is changed)...
                                              if(integrate_other_side_and_not_boundary) then
                                                  THETA_GDIFF( :, CV_NODJ ) =  THETA_GDIFF( :, CV_NODJ ) &
                                                      + FTHETA_T2 * SdevFuns%DETWEI( GI ) * DIFF_COEF_DIVDX * LOC_T_I ! Diffusion contribution
                                              endif
                                          END IF
                                      END IF ! endif of IF ( on_domain_boundary ) THEN ELSE

                                      !Assemble diagonal of the matrix of node cv_nodi
                                      LOC_MAT_II = LOC_MAT_II +  FTHETA_T2 * SdevFuns%DETWEI( GI ) * NDOTQNEW * ( 1. - INCOME ) * LIMD! Advection
                                      if (GOT_DIFFUS) LOC_MAT_II = LOC_MAT_II + FTHETA_T2 * SdevFuns%DETWEI( GI ) * DIFF_COEF_DIVDX
                                      if (VAD_activated .and. .not. ( pipe_face .and. vad_pipe_gate )) &
                                          LOC_MAT_II = LOC_MAT_II + LIMT2 * SdevFuns%DETWEI( GI ) * CAP_DIFF_COEF_DIVDX
                                      if (.not.conservative_advection) LOC_MAT_II = LOC_MAT_II - ( ONE_M_CV_BETA ) * SdevFuns%DETWEI( GI ) * &
                                          ( FTHETA_T2 * NDOTQNEW * LIMD + ONE_M_FTHETA_T2OLD * NDOTQOLD * LIMDOLD )
                                      if (on_domain_boundary) LOC_MAT_II = LOC_MAT_II + SdevFuns%DETWEI( GI ) * ROBIN2

                                      !Assemble diagonal of the matrix of node cv_nodj
                                      if(integrate_other_side_and_not_boundary) then
                                        LOC_MAT_JJ = LOC_MAT_JJ -  FTHETA_T2_J * SdevFuns%DETWEI( GI ) * NDOTQNEW * INCOME * LIMD! Advection
                                        if (GOT_DIFFUS) LOC_MAT_JJ = LOC_MAT_JJ + FTHETA_T2 * SdevFuns%DETWEI( GI ) * DIFF_COEF_DIVDX
                                        if (VAD_activated .and. .not. ( pipe_face .and. vad_pipe_gate )) &
                                          LOC_MAT_JJ = LOC_MAT_JJ +  LIMT2 * SdevFuns%DETWEI( GI ) * CAP_DIFF_COEF_DIVDX
                                        if (.not.conservative_advection) LOC_MAT_JJ = LOC_MAT_JJ + ( ONE_M_CV_BETA ) * SdevFuns%DETWEI( GI ) * &
                                          ( FTHETA_T2_J * NDOTQNEW * LIMD + ONE_M_FTHETA_T2OLD_J * NDOTQOLD * LIMDOLD )
                                      endif

                                      IF ( GET_GTHETA ) THEN
                                          THETA_GDIFF( :, CV_NODI ) =  THETA_GDIFF( :, CV_NODI ) &
                                              -  FTHETA_T2 * SdevFuns%DETWEI( GI ) * DIFF_COEF_DIVDX * LOC_T_I & ! Diffusion contribution
                                              -  SdevFuns%DETWEI( GI ) * robin1 * LOC_T_I  ! Robin bc
                                          if(integrate_other_side_and_not_boundary) then
                                              THETA_GDIFF( :, CV_NODJ ) =  THETA_GDIFF( :, CV_NODJ ) &
                                                  -  FTHETA_T2 * SdevFuns%DETWEI( GI ) * DIFF_COEF_DIVDX * LOC_T_J ! Diffusion contribution
                                          endif
                                      END IF
                                  END IF  ! ENDOF IF ( GETMAT ) THEN

                                  ! Put results into the RHS vector
                                  LOC_CV_RHS_I =  LOC_CV_RHS_I  &
                                         ! subtract 1st order adv. soln.
                                      + FTHETA_T2 * NDOTQNEW * SdevFuns%DETWEI( GI ) * LIMD * FVT * BCZERO &
                                      -  SdevFuns%DETWEI( GI ) * ( FTHETA_T2 * NDOTQNEW * LIMDT &
                                      + ONE_M_FTHETA_T2OLD* NDOTQOLD * LIMDTOLD ) ! hi order adv
                                  ! Subtract out 1st order term non-conservative adv.
                                      if (GOT_DIFFUS) LOC_CV_RHS_I =  LOC_CV_RHS_I &
                                          + ONE_M_FTHETA_T2OLD * SdevFuns%DETWEI(GI) * DIFF_COEFOLD_DIVDX &
                                          * ( LOC_TOLD_J - LOC_TOLD_I )
                                      if (VAD_activated .and. .not. ( pipe_face .and. vad_pipe_gate )) &
                                          LOC_CV_RHS_I =  LOC_CV_RHS_I &
                                          - LIMT2* SdevFuns%DETWEI(GI) * CAP_DIFF_COEF_DIVDX &  ! capillary pressure stabilization term..
                                          * ( LOC_T_J - LOC_T_I )
                                      if (on_domain_boundary) LOC_CV_RHS_I =  LOC_CV_RHS_I &
                                          + SdevFuns%DETWEI( GI ) * ROBIN1


                                  if(integrate_other_side_and_not_boundary) then
                                      LOC_CV_RHS_J =  LOC_CV_RHS_J  &
                                             ! subtract 1st order adv. soln.
                                          - FTHETA_T2_J * NDOTQNEW * SdevFuns%DETWEI( GI ) * LIMD * FVT * BCZERO &
                                          +  SdevFuns%DETWEI( GI ) * ( FTHETA_T2_J * NDOTQNEW * LIMDT &
                                          + ONE_M_FTHETA_T2OLD_J * NDOTQOLD * LIMDTOLD )
                                      if (GOT_DIFFUS) LOC_CV_RHS_J =  LOC_CV_RHS_J  &
                                          + ONE_M_FTHETA_T2OLD_J * SdevFuns%DETWEI(GI) * DIFF_COEFOLD_DIVDX &
                                          * ( LOC_TOLD_I - LOC_TOLD_J )
                                      if (VAD_activated .and. .not. ( pipe_face .and. vad_pipe_gate )) &
                                          LOC_CV_RHS_J =  LOC_CV_RHS_J  &
                                          - LIMT2 * SdevFuns%DETWEI(GI) * CAP_DIFF_COEF_DIVDX & ! capillary pressure stabilization term..
                                          * ( LOC_T_I - LOC_T_J )

                                  endif
                                  IF ( GET_GTHETA ) THEN
                                      THETA_GDIFF( :, CV_NODI ) =  THETA_GDIFF( :, CV_NODI ) &
                                          + (1.-FTHETA_T2) * SdevFuns%DETWEI(GI) * DIFF_COEFOLD_DIVDX &
                                          * ( LOC_TOLD_J - LOC_TOLD_I ) &
                                          ! Robin bc
                                          + SdevFuns%DETWEI( GI ) * robin2
                                      if(integrate_other_side_and_not_boundary) then
                                          THETA_GDIFF( :, CV_NODJ ) =  THETA_GDIFF( :, CV_NODJ ) &
                                              + (1.-FTHETA_T2) * SdevFuns%DETWEI(GI) * DIFF_COEFOLD_DIVDX &
                                              * ( LOC_TOLD_I - LOC_TOLD_J )
                                      endif
                                  END IF
                                  ! this is for the internal energy equation source term..
                                  ! This is to introduce the compressibility term due to expansion and therefore the divergence of the velocity is non-zero
                                  !for wells this is not straightforward <= need to CHANGE THIS FOR COMPRESSIBILITY
                                  IF ( THERMAL .and. Mdims%npres == 1) THEN
                                      THERM_FTHETA = 1.0
                                          VOL_FRA_FLUID_I = 1.0
                                          VOL_FRA_FLUID_J = 1.0
                                      LOC_CV_RHS_I = LOC_CV_RHS_I&
                                          - CV_P( 1, 1, CV_NODI ) * SdevFuns%DETWEI( GI ) * ( &
                                          THERM_FTHETA * NDOTQNEW * LIMT2 &
                                          + ( 1. - THERM_FTHETA ) * NDOTQOLD * LIMT2OLD )*VOL_FRA_FLUID_I
                                      if ( integrate_other_side_and_not_boundary ) then
                                          LOC_CV_RHS_J = LOC_CV_RHS_J &
                                              + CV_P( 1, 1, CV_NODJ ) * SdevFuns%DETWEI( GI ) * ( &
                                              THERM_FTHETA * NDOTQNEW * LIMT2 &
                                              + ( 1. - THERM_FTHETA ) * NDOTQOLD * LIMT2OLD )*VOL_FRA_FLUID_J
                                      end if
                                  END IF ! THERMAL

                                  do iphase = 1, final_phase
                                      assembly_phase = iphase
                                      !For the RHS collapsing to assemble into phase 1 can be done just here
                                      if (loc_assemble_collapsed_to_one_phase) assembly_phase = 1
                                      call addto(Mmat%CV_RHS,assembly_phase, CV_NODI,LOC_CV_RHS_I(iphase))
                                      call addto(Mmat%CV_RHS,assembly_phase, CV_NODJ,LOC_CV_RHS_J(iphase))
                                      !Introduce the information into the petsc_ACV matrix
                                      call addto(Mmat%petsc_ACV,assembly_phase,assembly_phase,cv_nodi,cv_nodi, LOC_MAT_II(iphase) )
                                      call addto(Mmat%petsc_ACV,assembly_phase,assembly_phase,cv_nodj,cv_nodj, LOC_MAT_JJ(iphase) )
                                      call addto(Mmat%petsc_ACV,assembly_phase,assembly_phase,cv_nodi,cv_nodj, LOC_MAT_IJ(iphase) )
                                      call addto(Mmat%petsc_ACV,assembly_phase,assembly_phase,cv_nodj,cv_nodi, LOC_MAT_JI(iphase) )
                                  end do
                              ENDIF Conditional_GETCV_DISC

                            !Finally store fluxes across all the boundaries either for mass conservation check or mass outflux
                            if (compute_outfluxes .and. on_domain_boundary) then
                              call update_outfluxes(bcs_outfluxes,bcs_outfluxes_mass, bcs_outfluxes_vol, outfluxes, sele, cv_nodi,  SdevFuns%DETWEI(gi), &
                                ndotqnew * SdevFuns%DETWEI(gi) * LIMT, ndotqnew * SdevFuns%DETWEI(gi) * LIMDT, & !Vol_flux and Mass_flux
                                old_tracer, outfluxes_fields, 1, final_phase )
                            end if

                          endif ! if(CV_NODJ.ge.CV_NODI) then
                      END IF Conditional_integration
                  END DO Loop_GCOUNT
              END DO Loop_CV_ILOC
          END DO Loop_Elements
          if ( cfs_store ) then
              if ( allocated( cty_mass_mn ) ) then
                  if ( size( cty_mass_mn ) /= size( MASS_MN_PRES ) ) deallocate( cty_mass_mn )
              end if
              if ( .not. allocated( cty_mass_mn ) ) allocate( cty_mass_mn( size( MASS_MN_PRES ) ) )
              cty_mass_mn = MASS_MN_PRES
              if ( allocated( cty_deriv_store ) ) then
                  if ( size( cty_deriv_store, 1 ) /= size( DERIV, 1 ) .or. size( cty_deriv_store, 2 ) /= size( DERIV, 2 ) ) &
                      deallocate( cty_deriv_store )
              end if
              if ( .not. allocated( cty_deriv_store ) ) allocate( cty_deriv_store( size( DERIV, 1 ), size( DERIV, 2 ) ) )
              cty_deriv_store = DERIV
              cty_face_side_valid = .true.
              cty_face_side_nface = GLOBAL_FACE; cty_face_side_nphase = final_phase
              cty_face_side_totele = Mdims%totele; cty_face_side_nonods = Mdims%cv_nonods
              cty_face_side_xsum = cfs_xsum; cty_face_side_csum = cfs_csum
              if ( allocated( cty_den_store ) ) then
                  if ( size( cty_den_store, 1 ) /= size( DEN_ALL, 1 ) .or. size( cty_den_store, 2 ) /= size( DEN_ALL, 2 ) ) &
                      deallocate( cty_den_store )
              end if
              if ( .not. allocated( cty_den_store ) ) allocate( cty_den_store( size( DEN_ALL, 1 ), size( DEN_ALL, 2 ) ) )
              cty_den_store = DEN_ALL
              cty_den_frozen = .false.
              if ( freeze_pressure_in_density .and. allocated( DEN_PFROZEN ) ) then
                  if ( size( DEN_PFROZEN, 1 ) == size( DEN_ALL, 1 ) .and. size( DEN_PFROZEN, 2 ) == size( DEN_ALL, 2 ) ) &
                      cty_den_frozen = ( maxval( abs( DEN_ALL - DEN_PFROZEN ) ) == 0.0 )
              end if
          end if
          if ( cfs_reuse .and. GLOBAL_FACE /= cty_face_side_nface ) cty_face_side_valid = .false.
          IF(GET_GTHETA) THEN
              DO CV_NODI = 1, Mdims%cv_nonods
                  THETA_GDIFF(:, CV_NODI) = THETA_GDIFF(:, CV_NODI) / MASS_CV(CV_NODI)
              END DO
          ENDIF
          if ( cfs_den .and. GETCV_DISC ) then
              cfs_pold => extract_tensor_field( packed_state, "PackedOldFEPressure" )
              if ( size( cfs_pold%val, 3 ) == Mdims%cv_nonods .and. size( pressure%val, 3 ) == Mdims%cv_nonods ) then
                  allocate( cfs_den_star( final_phase, Mdims%cv_nonods ) )
                  do cfs_i = 1, Mdims%cv_nonods
                      cfs_dp = 0.0
                      do cfs_count = Mspars%CMC%fin( cfs_i ), Mspars%CMC%fin( cfs_i + 1 ) - 1
                          cfs_j = Mspars%CMC%col( cfs_count )
                          ! Lumped storage
                          if ( lump_porous_storage ) cfs_j = cfs_i
                          cfs_dp = cfs_dp + cty_mass_mn( cfs_count ) * ( pressure%val( 1, 1, cfs_j ) - cfs_pold%val( 1, 1, cfs_j ) )
                      end do
                      cfs_den_star( 1:final_phase, cfs_i ) = DEN_PFROZEN( 1:final_phase, cfs_i ) &
                          + cty_deriv_store( 1:final_phase, cfs_i ) * cfs_dp / MASS_CV( cfs_i )
                      if ( cfs_th ) cfs_den_star( 1:final_phase, cfs_i ) = cfs_den_star( 1:final_phase, cfs_i ) &
                          * cfs_cpn( 1:final_phase, cfs_i )
                  end do
                  if ( any( cfs_den_star /= cfs_den_star ) .or. maxval( abs( cfs_den_star ) ) > huge( 1.0 ) &
                      .or. minval( cfs_den_star ) <= 0.0 ) deallocate( cfs_den_star )
              end if
          end if
          !Add compressibility to the transport equation/add time derivative term
          Conditional_GETCV_DISC2: IF( GETCV_DISC ) THEN ! Obtain the CV discretised advection/diffusion equations
              Loop_CVNODI2: DO CV_NODI = 1, Mdims%cv_nonods ! Put onto the diagonal of the matrix

                ! Generate local variables (to avoid slicing) ***************
                LOC_T_I = T_ALL(1:final_phase, cv_nodi); LOC_TOLD_I = TOLD_ALL(1:final_phase, cv_nodi)
                LOC_DEN_I =DEN_ALL(1:final_phase, cv_nodi); LOC_DENOLD_I = DENOLD_ALL(1:final_phase, cv_nodi)
                if ( allocated( cfs_den_star ) ) LOC_DEN_I = cfs_den_star( 1:final_phase, cv_nodi )
                if (use_volume_frac_T2) then
                  LOC_T2_I = T2_ALL(1:final_phase, cv_nodi); LOC_T2OLD_I = T2OLD_ALL(1:final_phase, cv_nodi)
                end if


                  LOC_CV_RHS_I=0.0; LOC_MAT_II =0.
                  R_PHASE = MEAN_PORE_CV( 1, CV_NODI ) * Mass_CV( CV_NODI ) / DT
                  if (have_porosity_total) R_PHASE_TOTAL = MEAN_PORE_CV_TOTAL( 1, CV_NODI ) * Mass_CV( CV_NODI ) / DT

                  IF ( THERMAL .and. Mdims%npres == 1) THEN
                      LOC_CV_RHS_I = LOC_CV_RHS_I &
                          - CV_P( 1, 1, CV_NODI ) * ( Mass_CV( CV_NODI ) / DT ) * ( LOC_T2_I - LOC_T2OLD_I)
                  END IF

                  IF ( GOT_T2 ) THEN
                    DO IPHASE = 1,final_phase!to avoid slicing sourct_all
                      LOC_CV_RHS_I(iphase) = LOC_CV_RHS_I(iphase)  + Mass_CV(CV_NODI) * SOURCT_ALL( iphase, CV_NODI )
                    end do
                      if (thermal .and. is_porous_media) then
                        if (have_porosity_total) then
                          !In this case for the time-integration term the effective rho Cp is a combination of the porous media
                          ! and the fluids. Here we add the porous media contribution. Multiplied by the saturation so we use the same
                          !paradigm that for the phases, but in the equations it isn't, but here because we iterate over phases and collapse
                          !this is required
                          LOC_MAT_II = LOC_MAT_II + porous_heat_coef( CV_NODI ) * LOC_T2_I &
                                  * R_PHASE_TOTAL * (1-MEAN_PORE_CV_TOTAL( 1, CV_NODI ))/MEAN_PORE_CV_TOTAL( 1, CV_NODI )

                          !R_PHASE_TOTAL includes the porosity. Since in this case we are interested in what is NOT porous
                              !we divide to remove that term and multiply by the correct term (1-porosity)
                          LOC_CV_RHS_I=LOC_CV_RHS_I  &
                          + (CV_BETA * porous_heat_coef_old( CV_NODI ) * LOC_T2OLD_I &
                          + (ONE_M_CV_BETA) * porous_heat_coef( CV_NODI ) * LOC_T2_I ) &
                          * R_PHASE_TOTAL * LOC_TOLD_I* (1-MEAN_PORE_CV_TOTAL( 1, CV_NODI ))/MEAN_PORE_CV_TOTAL( 1, CV_NODI )
                        else
                          !In this case for the time-integration term the effective rho Cp is a combination of the porous media
                          ! and the fluids. Here we add the porous media contribution. Multiplied by the saturation so we use the same
                          !paradigm that for the phases, but in the equations it isn't, but here because we iterate over phases and collapse
                          !this is required
                          LOC_MAT_II = LOC_MAT_II + porous_heat_coef( CV_NODI ) * LOC_T2_I &
                                  * R_PHASE * (1-MEAN_PORE_CV( 1, CV_NODI ))/MEAN_PORE_CV( 1, CV_NODI )

                          !R_PHASE includes the porosity. Since in this case we are interested in what is NOT porous
                              !we divide to remove that term and multiply by the correct term (1-porosity)
                          LOC_CV_RHS_I=LOC_CV_RHS_I  &
                          + (CV_BETA * porous_heat_coef_old( CV_NODI ) * LOC_T2OLD_I &
                          + (ONE_M_CV_BETA) * porous_heat_coef( CV_NODI ) * LOC_T2_I ) &
                          * R_PHASE * LOC_TOLD_I* (1-MEAN_PORE_CV( 1, CV_NODI ))/MEAN_PORE_CV( 1, CV_NODI )
                        end if
                      end if

                      IF (thermal) THEN
                        IF (have_porosity_total) THEN
                          LOC_MAT_II = LOC_MAT_II + LOC_DEN_I * LOC_T2_I * R_PHASE_TOTAL
                          LOC_CV_RHS_I = LOC_CV_RHS_I + (CV_BETA * LOC_DENOLD_I * LOC_T2OLD_I &
                                            +(ONE_M_CV_BETA) * LOC_DEN_I * LOC_T2_I ) * R_PHASE_TOTAL * LOC_TOLD_I
                        ELSE
                          LOC_MAT_II = LOC_MAT_II + LOC_DEN_I * LOC_T2_I * R_PHASE
                          LOC_CV_RHS_I = LOC_CV_RHS_I + (CV_BETA * LOC_DENOLD_I * LOC_T2OLD_I &
                                            +(ONE_M_CV_BETA) * LOC_DEN_I * LOC_T2_I ) * R_PHASE * LOC_TOLD_I
                        END IF
                      ELSE
                        ! For salt or other scalar equations, use effective porosity only
                        LOC_MAT_II = LOC_MAT_II + LOC_DEN_I * LOC_T2_I * R_PHASE
                        LOC_CV_RHS_I = LOC_CV_RHS_I + (CV_BETA * LOC_DENOLD_I * LOC_T2OLD_I &
                                          +(ONE_M_CV_BETA) * LOC_DEN_I * LOC_T2_I ) * R_PHASE * LOC_TOLD_I
                      END IF

                  ELSE

                    !Diagonal term Vol/dt * rho and accompaniying rhs term
                    IF (have_porosity_total) THEN
                      LOC_MAT_II = LOC_MAT_II + LOC_DEN_I * R_PHASE_TOTAL
                      DO IPHASE = 1, final_phase
                        LOC_CV_RHS_I(IPHASE) = LOC_CV_RHS_I(IPHASE) + Mass_CV(CV_NODI) * SOURCT_ALL(IPHASE, CV_NODI) + &
                          (CV_BETA * LOC_DENOLD_I(IPHASE) + &
                           (ONE_M_CV_BETA) * LOC_DEN_I(IPHASE)) * R_PHASE_TOTAL(IPHASE) * LOC_TOLD_I(IPHASE)
                      END DO
                    ELSE
                      LOC_MAT_II = LOC_MAT_II + LOC_DEN_I * R_PHASE
                      DO IPHASE = 1, final_phase
                        LOC_CV_RHS_I(IPHASE) = LOC_CV_RHS_I(IPHASE) + Mass_CV(CV_NODI) * SOURCT_ALL(IPHASE, CV_NODI) + &
                          (CV_BETA * LOC_DENOLD_I(IPHASE) + &
                           (ONE_M_CV_BETA) * LOC_DEN_I(IPHASE)) * R_PHASE(IPHASE) * LOC_TOLD_I(IPHASE)
                      END DO
                    END IF

                  END IF

                  Conditional_GETMAT2: IF ( GETMAT .and. have_absorption) THEN

                    !Absorption directly introduced into Mmat%petsc_ACV
                    DO jphase=1,final_phase
                        do iphase=1, final_phase
                             call addto(Mmat%petsc_ACV,IPHASE,JPHASE, &
                             cv_nodi, cv_nodi, Mass_CV( CV_NODI ) * ABSORBT_ALL( iphase, jphase, CV_NODI ))
                      end do
                    end do
                  END IF Conditional_GETMAT2


                  do iphase = 1, final_phase
                      assembly_phase = iphase
                      !For the RHS collapsing to assemble into phase 1 can be done just here
                      if (loc_assemble_collapsed_to_one_phase) assembly_phase = 1
                      call addto(Mmat%CV_RHS,assembly_phase, CV_NODI,LOC_CV_RHS_I(IPHASE))
                      !Introduce the information into the petsc_ACV matrix
                      call addto(Mmat%petsc_ACV,assembly_phase,assembly_phase,cv_nodi,cv_nodi, LOC_MAT_II(iphase) )
                end do
              END DO Loop_CVNODI2
          END IF Conditional_GETCV_DISC2

          IF ( GETCT ) THEN
            W_SUM_ONE1 = 0.0 !If == 1.0 applies constraint to T
            if (Solve_all_phases .and. final_phase > 1) W_SUM_ONE1 = 1.0
            W_SUM_ONE2 = 0.0 !If == 1.0 applies constraint to TOLD !sprint_to_do Unnecessary, should be removed
            DIAG_SCALE_PRES = 0.0
            DO CV_NODI = 1, Mdims%cv_nonods
              ! Generate local variables (to avoid slicing) ***************
              LOC_T_I = T_ALL(1:final_phase, cv_nodi); LOC_TOLD_I = TOLD_ALL(1:final_phase, cv_nodi)
              LOC_DEN_I =DEN_ALL(1:final_phase, cv_nodi); LOC_DENOLD_I = DENOLD_ALL(1:final_phase, cv_nodi)
              if (use_volume_frac_T2) then
                LOC_T2_I = T2_ALL(1:final_phase, cv_nodi); LOC_T2OLD_I = T2OLD_ALL(1:final_phase, cv_nodi)
              end if

              ct_rhs_phase=0.0 ; DIAG_SCALE_PRES_phase=0.0
              IPRES=1
              R_PRES(IPRES) = MASS_CV(CV_NODI ) * MEAN_PORE_CV( IPRES, CV_NODI ) / DT
              ! Add constraint to force sum of volume fracts to be unity...
                 ! W_SUM_ONE==1 applies the constraint
                 ! W_SUM_ONE==0 does NOT apply the constraint
              if ( Solve_all_phases) call addto(Mmat%CT_RHS,IPRES,cv_nodi,&
                  - ( W_SUM_ONE1 - W_SUM_ONE2 ) * R_PRES(IPRES))
              do iphase = 1, final_phase
                ct_rhs_phase(iphase)=ct_rhs_phase(iphase) &
                    - R_PRES(1) * ( &
                    + (1.0-W_SUM_ONE1) * LOC_T_I(iphase) - (1.0-W_SUM_ONE2) * LOC_TOLD_I(iphase) &
                    + (( LOC_TOLD_I(iphase) * ( LOC_DEN_I(iphase) - LOC_DENOLD_I(iphase) ) ) * T_ALL( iphase, CV_NODI ) ) / LOC_DEN_I(iphase) )

                DIAG_SCALE_PRES_phase( iphase ) = DIAG_SCALE_PRES_phase( iphase ) &
                    + MEAN_PORE_CV( 1, CV_NODI ) * LOC_T_I( iphase ) * DERIV( iphase, CV_NODI ) / ( DT * LOC_DEN_I(iphase) )

                ct_rhs_phase(iphase)=ct_rhs_phase(iphase)  &
                    + Mass_CV(CV_NODI ) * SOURCT_ALL( iphase, CV_NODI ) / LOC_DEN_I(iphase)
                IF ( HAVE_ABSORPTION ) THEN
                     DO JPHASE = 1, final_phase
                        ct_rhs_phase(iphase)=ct_rhs_phase(iphase)  &
                           - Mass_CV( CV_NODI ) * ABSORBT_ALL( iphase, JPHASE, CV_NODI ) * LOC_T_I( JPHASE ) / LOC_DEN_I(iphase)
                   END DO
                END IF
              end do

              !Introduce into the RHS
              call addto(Mmat%CT_RHS, 1, cv_nodi, SUM( ct_rhs_phase) )
              !and diagonal scaling
              DIAG_SCALE_PRES( 1,CV_NODI ) = DIAG_SCALE_PRES( 1,CV_NODI ) + sum( DIAG_SCALE_PRES_phase(1:final_phase))
            END DO
          END IF

             !deallocate(R_PRES,R_PHASE,MEAN_PORE_CV_PHASE)
          !Assemble the part of the wells matrix and create corresponding RHS, absoprtions, etc.
          pipes_thermal_consistent = cfs_th
          if (Mdims%npres >1) call ASSEMBLE_PIPE_TRANSPORT_AND_CTY( state, packed_state, tracer, den_all, denold_all, &
                                final_phase, &! final_phase => reservoir domain
                                Mdims, ndgln, DERIV, CV_P, SOURCT_ALL, ABSORBT_ALL, WIC_T_BC_ALL,WIC_D_BC_ALL, WIC_U_BC_ALL, &
                                SUF_T_BC_ALL,SUF_D_BC_ALL,SUF_U_BC_ALL, getcv_disc, getct, .false., .true., Mmat, Mspars, upwnd, GOT_T2, DT, &
                                pipes_aux, DIAG_SCALE_PRES_COUP, DIAG_SCALE_PRES,mean_pore_cv, MEAN_PORE_CV_TOTAL, eles_with_pipe, thermal,&
                                CV_BETA, MASS_CV, INV_B, MASS_ELE, bcs_outfluxes, bcs_outfluxes_mass, bcs_outfluxes_vol, outfluxes,&
                                porous_heat_coef, loc_assemble_collapsed_to_one_phase, TDIFFUSION=TDIFFUSION )
          pipes_thermal_consistent = .false.

          if ( cfs_rc .and. GETCV_DISC .and. ( ( .not. loc_assemble_collapsed_to_one_phase ) .or. cfs_th ) ) then
              do cfs_i = 1, Mdims%cv_nonods
                  cfs_val = DEN_ALL( 1, cfs_i ) * cty_residual_store( 1, cfs_i )
                  if ( abs( cty_residual_store( 1, cfs_i ) ) * DT <= MASS_CV( cfs_i ) * MEAN_PORE_CV( 1, cfs_i ) &
                      .and. abs( cfs_val ) < huge( 1.0 ) ) call addto( Mmat%petsc_ACV, 1, 1, cfs_i, cfs_i, cfs_val )
              end do
              if ( Mdims%npres > 1 .and. associated( pipes_aux%MASS_PIPE ) ) then
                  if ( size( pipes_aux%MASS_PIPE ) == Mdims%cv_nonods .and. size( DEN_ALL, 1 ) >= 1 + Mdims%n_in_pres ) then
                      do cfs_i = 1, Mdims%cv_nonods
                          if ( pipes_aux%MASS_PIPE( cfs_i ) <= 1.0e-16 ) cycle
                          cfs_val = DEN_ALL( 1 + Mdims%n_in_pres, cfs_i ) * cty_residual_store( 2, cfs_i )
                          if ( abs( cty_residual_store( 2, cfs_i ) ) * DT <= pipes_aux%MASS_PIPE( cfs_i ) * MEAN_PORE_CV( Mdims%npres, cfs_i ) &
                              .and. abs( cfs_val ) < huge( 1.0 ) ) call addto( Mmat%petsc_ACV, 2, 2, cfs_i, cfs_i, cfs_val )
                      end do
                  end if
              end if
          end if
          if ( compute_outfluxes) then
              !Calculate final outfluxes and mass balance in the domain
              call mass_conservation_check_and_outfluxes(calculate_mass_delta, outfluxes, DEN_ALL, 2)
          endif
          ! Deallocating temporary working arrays
          call deallocate_multi_dev_shape_funs(SdevFuns)

          if (NFIELD>0 ) THEN
            IF( DOWNWIND_EXTRAP_INDIVIDUAL( NFIELD ) ) THEN
                call deallocate_multi_dev_shape_funs(FSdevFuns) !!-ao this is also new
                call deallocate_multi_shape_funs(FE_funs) !!-ao this is also new
            END IF
        endif

        call deallocate(tracer_BCs)
        call deallocate(tracer_BCs_robin2)
        call deallocate(density_BCs)
        call deallocate(velocity_BCs)
        if(got_free_surf .or. is_porous_media .or. Mmat%CV_pressure) call deallocate(pressure_BCs)
        if (present(saturation)) then
            call deallocate(saturation_BCs)
            call deallocate(saturation_BCs_robin2)
        end if

        !   IF(GETCT) THEN
        !       DEALLOCATE( JCOUNT_KLOC )
        !   ENDIF
        !   DEALLOCATE(T2UPWIND_MAT_ALL)
        !   DEALLOCATE(T2OLDUPWIND_MAT_ALL)
        !   deallocate (FXGI_ALL); deallocate (int_UDGI_ALL); deallocate (A_STAR_X_ALL); deallocate (VEC_VEL2); deallocate (courant_or_minus_one_new)
        !   deallocate (int_XI_LIMIT); deallocate (P_STAR); deallocate (U_DOT_GRADF_GI); deallocate (A_STAR_F); deallocate (RESIDGI)
        !   deallocate (ELE_LENGTH_SCALE);deallocate (FEMFGI);deallocate (RGRAY);deallocate (DIFF_COEF);deallocate (COEF);deallocate (RSCALE)
        !   deallocate (COEF2);deallocate (FEMFGI_CENT);deallocate (FEMFGI_UP);deallocate (UBCZERO)

          !These three variables are allocated simultaneously so only one need to be checked
          if (allocated(suf_t_bc)) deallocate( suf_t_bc, suf_t_bc_rob1, suf_t_bc_rob2)
          if (VAD_activated) deallocate(CAP_DIFFUSION)
          if ( allocated( cfs_den_save ) ) then
              DEN_ALL = cfs_den_save
              deallocate( cfs_den_save )
          end if
          if ( allocated( cfs_den_star ) ) deallocate( cfs_den_star )
          if ( allocated( cfs_denold_save ) ) then
              DENOLD_ALL = cfs_denold_save
              deallocate( cfs_denold_save )
          end if
          if ( allocated( cfs_cpn ) ) deallocate( cfs_cpn )
          if ( allocated( cfs_cpo ) ) deallocate( cfs_cpo )
          ewrite(3,*) 'Leaving CV_ASSEMB'
          if (allocated(bcs_outfluxes)) deallocate(bcs_outfluxes)
          if (allocated(bcs_outfluxes_mass)) deallocate(bcs_outfluxes_mass)
          if (allocated(bcs_outfluxes_vol)) deallocate(bcs_outfluxes_vol)

          RETURN
      contains

    SUBROUTINE APPLY_ENO_2_T(LIMF, T_ALL,TOLD_ALL, FEMT_ALL,FEMTOLD_ALL, INCOME,INCOMEOLD, IGOT_T_PACK, &
        CV_NODI, CV_NODJ, X_NODI, X_NODJ, CV_ILOC, CV_JLOC, &
        ELE, CV_NONODS, NDIM, NPHASE,  &
        CV_NLOC,TOTELE, X_NDGLN, CV_NDGLN,  &
        X_ALL,FACE_ELE,NFACE,BETWEEN_ELEMENTS, SCVFEN, SCVFENx, GI, INV_JAC, &
        UGI, on_domain_boundary )
        ! Apply ENO method to T and TOLD_ALL and put the limited values in LIMF
        IMPLICIT NONE
        REAL INFINY
        INTEGER ngi_one
        PARAMETER(INFINY=1.E+20)
        PARAMETER(ngi_one=1)
        ! If ENO_ALL_THREE use all 3 to find TGI ENO value...
        ! else use the upwind value and current element value.
        LOGICAL, PARAMETER :: ENO_ALL_THREE =  .false.   !.TRUE.
        ! If FOR_DG_ONLY_BETWEEN_ELE use fem INSIDE element for DG
        LOGICAL, PARAMETER :: FOR_DG_ONLY_BETWEEN_ELE = .TRUE.
        ! Use ENO only where there is an oscillation as it can be a bit dissipative.
        LOGICAL, PARAMETER :: ENO_ONLY_WHERE_OSCILLATE = .TRUE.
        ! Simple ENO - somewhat dispersive
        LOGICAL, PARAMETER :: SIMPLE_ENO = .FALSE.
        ! RELAX_DOWN_WIND_2_CURRENT_ELE=1.0 (use upwind only), RELAX_DOWN_WIND_2_CURRENT_ELE=0 (use downwind in ENO)
        REAL, PARAMETER :: RELAX_DOWN_WIND_2_CURRENT_ELE = 1.0

        INTEGER, intent(in) :: ELE,CV_NONODS,CV_NLOC,TOTELE,NDIM,NPHASE,NFACE,GI
        INTEGER, intent(in) :: CV_NODI, CV_NODJ, X_NODI, X_NODJ, CV_ILOC, CV_JLOC
        REAL, dimension(:), intent(inout) :: LIMF
        REAL, dimension(:,:), intent(in) :: T_ALL,TOLD_ALL,FEMT_ALL,FEMTOLD_ALL
        REAL, dimension(:), intent(in) :: INCOME,INCOMEOLD
        INTEGER, dimension(:), intent(in) :: X_NDGLN,CV_NDGLN
        REAL, dimension(:,:), intent(in) :: X_ALL
        REAL, dimension(:,:), intent(in) :: SCVFEN, UGI
        INTEGER, dimension(:,:), intent(in) :: FACE_ELE
        LOGICAL, dimension(:,:), intent(in) :: IGOT_T_PACK
        LOGICAL, intent(in) :: BETWEEN_ELEMENTS, on_domain_boundary
        REAL, dimension(:,:,:), intent(in) :: INV_JAC, SCVFENx
        !
        !     Local variables...
        REAL, dimension(NDIM+1):: LOCCORDS
        REAL :: MINCOR,MINCORK
        !The dimension of the variables below should be NDIM, however, due to cross products
        !we need three dimensions
        REAL :: XVEC(NDIM),XPT(NDIM),XPT_GI(NDIM), UGI_normalised(ndim,nphase)
        REAL :: n(cv_nloc,ngi_one), nlx(cv_nloc,ngi_one), nly(cv_nloc,ngi_one), nlz(cv_nloc,ngi_one)
        REAL :: l1(ngi_one), l2(ngi_one), l3(ngi_one), l4(ngi_one), weight(ngi_one)
        REAL :: TGI_ELE(NPHASE*2),TGI_IN(NPHASE*2),TGI_OUT(NPHASE*2),W(NPHASE*2), TGI_DER_ELE(NDIM,NPHASE*2)
        REAL :: TGI(NPHASE*2),TUP(NPHASE*2), TGI_NEI(NPHASE*2), TGI_NEI2(NPHASE*2), INCOME_BOTH(2*NPHASE)
        REAL :: TGI_ELE_B(NPHASE*2), TGI_ELE_C(NPHASE*2)
        REAL :: ENO_ELE_MATWEI_IN(CV_NLOC),ENO_ELE_MATWEI_OUT(CV_NLOC),ENO_ELE_MATWEI(CV_NLOC,2)
        REAL :: RUP_WIN,MIN_TGI,MAX_TGI,dx, min_val, max_val
        LOGICAL :: QUADRATIC_ELEMENT,IS_CORNER_NOD_I,IS_CORNER_NOD_J,DISTCONTINUOUS_METHOD!, GOT_AN_OSC
        INTEGER :: ENO_ELE_NEI(2),LOCNODS(NDIM+1)
        INTEGER :: ELE2,SELE2,ELEWIC,ENO_ELE_NEI_IN,ENO_ELE_NEI_OUT,IPHASE2,CV_KLOC,IUP_DOWN
        INTEGER :: IFACE,NPHASE2,IPT, cv_nodk, cv_nodk_IN, cv_nodk_OUT, X_KNOD, I_OLD_NEW, IPHASE

        ! nothing to do (needed to apply bcs etc)...
        if ( on_domain_boundary ) return

        QUADRATIC_ELEMENT=( (NDIM==2).AND.(CV_NLOC==6) ) .OR. ( (NDIM==3).AND.(CV_NLOC==10) )
        NPHASE2=NPHASE*2
        DISTCONTINUOUS_METHOD=( CV_NONODS == TOTELE * CV_NLOC )


        if ( .true. ) then

            TGI_ELE=0.0
            do cv_kloc=1,cv_nloc
                cv_nodk = CV_NDGLN((ELE-1)*CV_NLOC + cv_kloc)
                TGI_ELE(1:NPHASE)=TGI_ELE(1:NPHASE) + SCVFEN(cv_Kloc,gi)*FEMT_ALL(:,cv_nodk)
                TGI_ELE(1+NPHASE:2*NPHASE)=TGI_ELE(1+NPHASE:2*NPHASE) + SCVFEN(cv_Kloc,gi)*FEMTOLD_ALL(:,cv_nodk)
            end do

        else

            TGI_ELE=0.0
            do cv_kloc=1,cv_nloc
                cv_nodk = CV_NDGLN((ELE-1)*CV_NLOC + cv_kloc)
                TGI_ELE(1:NPHASE)=TGI_ELE(1:NPHASE) + SCVFEN(cv_Kloc,gi)*T_ALL(:,cv_nodk)
                TGI_ELE(1+NPHASE:2*NPHASE)=TGI_ELE(1+NPHASE:2*NPHASE) + SCVFEN(cv_Kloc,gi)*TOLD_ALL(:,cv_nodk)
            end do

        end if


        if ( simple_eno ) then


            TGI_ELE=0.0
            do cv_kloc=1,cv_nloc
                cv_nodk = CV_NDGLN((ELE-1)*CV_NLOC + cv_kloc)
                TGI_ELE(1:NPHASE)=TGI_ELE(1:NPHASE) + SCVFEN(cv_Kloc,gi)*T_ALL(:,cv_nodk)
                TGI_ELE(1+NPHASE:2*NPHASE)=TGI_ELE(1+NPHASE:2*NPHASE) + SCVFEN(cv_Kloc,gi)*TOLD_ALL(:,cv_nodk)
            end do


            if(.true.) then

                ugi_normalised(:,1) = ugi(:,1) / max(1.e-7, sqrt(sum( ugi(:,1)**2) ))
                dx = 1.0 / max( 1.0e-7, maxval( abs(matmul( INV_JAC(:,:,GI), UGI_normalised(:,1)))  ) )

                TGI_der_ELE=0.0
                do cv_kloc=1,cv_nloc
                    cv_nodk = CV_NDGLN((ELE-1)*CV_NLOC + cv_kloc)
                    do iphase = 1, nphase
                        TGI_der_ELE(:,iphase)=TGI_der_ELE(:,iphase) + SCVFENx(:, cv_Kloc,gi)*T_ALL(iphase,cv_nodk)
                        TGI_der_ELE(:,iphase+NPHASE)=TGI_der_ELE(:,iphase+NPHASE) + SCVFENx(:,cv_Kloc,gi)*TOLD_ALL(iphase,cv_nodk)
                    end do
                end do

                do iphase = 1, nphase*2
                    TGI_ele_b( iphase ) = TGI_ele( iphase ) - 0.5 * dx * sum( ugi_normalised(:,1) * TGI_der_ELE(:,iphase) )
                    TGI_ele_c( iphase ) = TGI_ele( iphase ) + 0.5 * dx * sum( ugi_normalised(:,1) * TGI_der_ELE(:,iphase) )!opposite
                end do


                if ( .true. ) then
                    TUP(1:NPHASE)=(1.0-INCOME(1:NPHASE))*T_ALL(1:NPHASE,CV_NODI) + INCOME(1:NPHASE)*T_ALL(1:NPHASE,CV_NODJ)
                    TUP(1+NPHASE:2*NPHASE)=(1.0-INCOMEOLD(1:NPHASE))*TOLD_ALL(1:NPHASE,CV_NODI) + INCOMEOLD(1:NPHASE)*TOLD_ALL(1:NPHASE,CV_NODJ)


                    do iphase = 1, nphase*2

                        max_val=max( TGI_ele_b(iphase),TGI_ele_c(iphase), TGI_ele(iphase) )
                        min_val=min( TGI_ele_b(iphase),TGI_ele_c(iphase), TGI_ele(iphase) )


                        if ( TUP( iphase) < max_val .and. TUP( iphase) > min_val ) then
                            TGI_ele(iphase) = TUP( iphase)
                        else
                            if ( abs( TGI_ele_b( iphase ) - TUP( iphase ) )  < abs( TGI_ele( iphase ) - TUP( iphase ) ) ) then
                                if ( abs( TGI_ele_c( iphase ) - TUP( iphase ) )  < abs( TGI_ele_b( iphase ) - TUP( iphase ) ) ) then
                                    TGI_ele(iphase) = TGI_ele_C(iphase)
                                else
                                    TGI_ele(iphase) = TGI_ele_B(iphase)
                                end if
                            else
                                if ( abs( TGI_ele_c( iphase ) - TUP( iphase ) )  < abs( TGI_ele( iphase ) - TUP( iphase ) ) ) then
                                    TGI_ele(iphase) = TGI_ele_C(iphase)
                                end if
                            end if
                        end if
                    end do
                else
                    TGI_ele = TGI_ele_B
                endif

            end if


            IPT=1
            CALL PACK_LOC( LIMF(:), TGI_ele( 1:NPHASE ),    NPHASE, IPT, IGOT_T_PACK(:,1) ) ! T
            CALL PACK_LOC( LIMF(:), TGI_ele( 1+NPHASE:2*NPHASE ), NPHASE, IPT, IGOT_T_PACK(:,2) ) ! TOLD_ALL
            return
        end if


        TUP(1:NPHASE)=(1.0-INCOME(1:NPHASE))*T_ALL(1:NPHASE,CV_NODI) + INCOME(1:NPHASE)*T_ALL(1:NPHASE,CV_NODJ)
        TUP(1+NPHASE:2*NPHASE)=(1.0-INCOMEOLD(1:NPHASE))*TOLD_ALL(1:NPHASE,CV_NODI) + INCOMEOLD(1:NPHASE)*TOLD_ALL(1:NPHASE,CV_NODJ)

        !TUP(1:NPHASE)=(1.0-INCOME(1:NPHASE))*femT_ALL(1:NPHASE,CV_NODI) + INCOME(1:NPHASE)*FEMT_ALL(1:NPHASE,CV_NODJ)
        !TUP(1+NPHASE:2*NPHASE)=(1.0-INCOMEOLD(1:NPHASE))*femTOLD_ALL(1:NPHASE,CV_NODI) + INCOMEOLD(1:NPHASE)*FEMTOLD_ALL(1:NPHASE,CV_NODJ)

        W = 0.0 ! =0 means always apply ENO.
        IF(ENO_ONLY_WHERE_OSCILLATE) THEN
            ! Use ENO only where there is an oscillation as it can be a bit dissipative.
            !GOT_AN_OSC=.FALSE.
            IPT=1
            DO I_OLD_NEW=1,2
                DO IPHASE=1,NPHASE
                    IF(IGOT_T_PACK(IPHASE,1)) THEN
                        IPHASE2=IPHASE + (I_OLD_NEW-1)*NPHASE
                        W(IPHASE2)=(TUP(IPHASE2)-LIMF(IPT))/TOLFUN(TUP(IPHASE2)-TGI_ELE(IPHASE2))
                        W(IPHASE2)=MAX(0.0,MIN(1.0,W(IPHASE2) ))
                        ! W=0.0(full upwind);  W=1.0(high order no limiting)
                        !IF(W(IPHASE2)<0.9999) GOT_AN_OSC=.TRUE.
                        IPT=IPT+1
                    ENDIF
                END DO ! ENDOF DO IPHASE=1,NPHASE
            END DO ! ENDOF DO I_OLD_NEW=1,2
           ! Nothing to do if no oscillations detected...
        !        IF(.NOT.GOT_AN_OSC) RETURN
        ENDIF

        IF(DISTCONTINUOUS_METHOD.AND.(.NOT.BETWEEN_ELEMENTS).AND.FOR_DG_ONLY_BETWEEN_ELE) THEN ! Use fem INSIDE element for DG method...
            TGI = TGI_ELE
        ELSE

            xpt_GI=0.0
            do cv_kloc=1,cv_nloc
                X_knod=x_ndgln((ele-1)*cv_nloc+cv_kloc)
                xpt_GI(:)=xpt_GI(:)+SCVFEN(cv_kloc,gi)*x_all(:,X_kNOD)
            end do

            IS_CORNER_NOD_I=.TRUE.
            IS_CORNER_NOD_J=.TRUE.
            IF ( between_elements ) THEN
                XVEC(:)=0.0
            else
                IF(QUADRATIC_ELEMENT) THEN
                    XVEC(:)= - 0.75*(X_ALL(:,X_NODI)-X_ALL(:,X_NODJ)) ! Double the length scale because its a quadratic element
                    ! Is CV_JLOC a corner node...
                    IS_CORNER_NOD_I = (CV_ILOC==1).OR.(CV_ILOC==3).OR.(CV_ILOC==6).OR.(CV_ILOC==10)
                    IS_CORNER_NOD_J = (CV_JLOC==1).OR.(CV_JLOC==3).OR.(CV_JLOC==6).OR.(CV_JLOC==10)
                    !IF(IS_CORNER_NOD_J) XVEC(:)= - 0.75*(X_ALL(:,X_NODI)-X_ALL(:,X_NODJ)) ! half length scale because we are next to element boundary.
                    IF(IS_CORNER_NOD_I) XVEC(:)= + 0.75*(X_ALL(:,X_NODI)-X_ALL(:,X_NODJ)) ! half length scale because we are next to element boundary.
                ELSE ! linear element..
                    XVEC(:)= - 0.75*(X_ALL(:,X_NODI)-X_ALL(:,X_NODJ))
                 ENDIF
            endif

            DO IUP_DOWN=1,2 ! Consider both directions...

                RUP_WIN=REAL(2.-IUP_DOWN)*2.0 - 1.0
                XPT(:) = XPT_GI(:) + RUP_WIN*XVEC(:)
                IF(IUP_DOWN==2) THEN ! we might just consider the 2 neighbouring elements.
                    IF(  BETWEEN_ELEMENTS  &
                        .OR. (QUADRATIC_ELEMENT.AND.(IS_CORNER_NOD_I.or.IS_CORNER_NOD_J)) ) THEN
                        ENO_ELE_NEI(IUP_DOWN)  = ELEWIC
                        ENO_ELE_MATWEI(:,IUP_DOWN) = N(:,1)
                        EXIT ! Jump out of IUP_DOWN loop
                    ENDIF
                ENDIF

                ! Search for element this pt belongs to or nearest element excluding current element.
                MINCORK=-INFINY
                ELEWIC=0

                DO IFACE = 1, NFACE
                    ELE2 = FACE_ELE( IFACE, ELE )
                    SELE2 = MAX( 0, - ELE2 )
                    ELE2 = MAX( 0, + ELE2 )
                    IF(ELE2.NE.0) THEN

                        ! Neighbouring element...
                        IF(QUADRATIC_ELEMENT) THEN
                            LOCNODS(1)=X_NDGLN((ELE2-1)*CV_NLOC+1)
                            LOCNODS(2)=X_NDGLN((ELE2-1)*CV_NLOC+3)
                            LOCNODS(3)=X_NDGLN((ELE2-1)*CV_NLOC+6)
                            IF(NDIM==3) LOCNODS(4)=X_NDGLN((ELE2-1)*CV_NLOC+10)
                        else
                            LOCNODS(1:CV_NLOC)=X_NDGLN((ELE2-1)*CV_NLOC+1:(ELE2-1)*CV_NLOC+CV_NLOC)
                        ENDIF

                        CALL TRI_tet_LOCCORDS(Xpt, LOCCORDS,  &
                             ! The 3 corners of the tri...
                             X_ALL(:,LOCNODS(:)),NDIM,NDIM+1)

                        MINCOR=MINVAL( LOCCORDS(:) )

                        IF(MINCOR.GT.MINCORK) THEN
                            MINCORK=MINCOR
                            ELEWIC=ELE2
                        ENDIF

                    ENDIF ! ENDOF IF(ELE2.NE.0) THEN

                END DO ! ENDOF DO IFACE=1,NFACE

                ! FOR ELEMENT ELEWIC FIND THE VOLN COORD OF POINT
                IF(ELEWIC==0) ELEWIC=ELE
                ELE2=ELEWIC

                ! NEIGHBOURING element ELE2...

                IF(QUADRATIC_ELEMENT) THEN
                    LOCNODS(1)=X_NDGLN((ELE2-1)*CV_NLOC+1)
                    LOCNODS(2)=X_NDGLN((ELE2-1)*CV_NLOC+3)
                    LOCNODS(3)=X_NDGLN((ELE2-1)*CV_NLOC+6)
                    IF(NDIM==3) LOCNODS(4)=X_NDGLN((ELE2-1)*CV_NLOC+10)
                ELSE
                    LOCNODS(1:CV_NLOC)=X_NDGLN((ELE2-1)*CV_NLOC+1:(ELE2-1)*CV_NLOC+CV_NLOC)
                ENDIF

                CALL TRI_tet_LOCCORDS(Xpt_GI, LOCCORDS,&
                     ! The 3 corners of the tri...
                     X_ALL(:,LOCNODS(:)),NDIM,NDIM+1)

                L1(1) = LOCCORDS(1)
                L2(1) = LOCCORDS(2)
                L3(1) = LOCCORDS(3)
                L4(1) = LOCCORDS(NDIM+1)

                ! From  the local coordinates find the shape function value...
                call shatri( l1, l2, l3, l4, weight, (NDIM==3), &
                    cv_nloc, ngi_one, &
                    n, nlx, nly, nlz )

                ! could store these as STORE_ENO_ELE_NEI(IUP_DOWN,GI), ENO_ELE_MATWEI(CV_NLOC,IUP_DOWN,GI)
                ENO_ELE_NEI(IUP_DOWN)  = ELEWIC
                ENO_ELE_MATWEI(:,IUP_DOWN) = N(:,1)

            END DO ! DO IUP_DOWN=1,2

            ! now calculate ENO values at the quadrature pt **********************************...
            ! now calculate ENO values at the quadrature pt **********************************...
            !
            ENO_ELE_NEI_IN =ENO_ELE_NEI(1)
            ENO_ELE_NEI_OUT=ENO_ELE_NEI(2)

            ENO_ELE_MATWEI_IN(:) =ENO_ELE_MATWEI(:,1)
            ENO_ELE_MATWEI_OUT(:)=ENO_ELE_MATWEI(:,2)

            TGI_IN=0.0 ; TGI_OUT=0.0

            if (.true.) then

                do cv_kloc=1,cv_nloc
                    cv_nodk_IN  = CV_NDGLN((ENO_ELE_NEI_IN -1)*CV_NLOC + cv_kloc)
                    cv_nodk_OUT = CV_NDGLN((ENO_ELE_NEI_OUT-1)*CV_NLOC + cv_kloc)

                    TGI_IN(1:NPHASE)=TGI_IN(1:NPHASE) + ENO_ELE_MATWEI_IN(CV_KLOC)*FEMT_ALL(:,cv_nodk_IN)
                    TGI_OUT(1:NPHASE)=TGI_OUT(1:NPHASE) + ENO_ELE_MATWEI_OUT(CV_KLOC)*FEMT_ALL(:,cv_nodk_OUT)

                    TGI_IN(1+NPHASE:2*NPHASE)=TGI_IN(1+NPHASE:2*NPHASE) + ENO_ELE_MATWEI_IN(CV_KLOC)*FEMTOLD_ALL(:,cv_nodk_IN)
                    TGI_OUT(1+NPHASE:2*NPHASE)=TGI_OUT(1+NPHASE:2*NPHASE) + ENO_ELE_MATWEI_OUT(CV_KLOC)*FEMTOLD_ALL(:,cv_nodk_OUT)
                end do

            else
                do cv_kloc=1,cv_nloc
                    cv_nodk_IN  = CV_NDGLN((ENO_ELE_NEI_IN -1)*CV_NLOC + cv_kloc)
                    cv_nodk_OUT = CV_NDGLN((ENO_ELE_NEI_OUT-1)*CV_NLOC + cv_kloc)

                    TGI_IN(1:NPHASE)=TGI_IN(1:NPHASE) + ENO_ELE_MATWEI_IN(CV_KLOC)*T_ALL(:,cv_nodk_IN)
                    TGI_OUT(1:NPHASE)=TGI_OUT(1:NPHASE) + ENO_ELE_MATWEI_OUT(CV_KLOC)*T_ALL(:,cv_nodk_OUT)

                    TGI_IN(1+NPHASE:2*NPHASE)=TGI_IN(1+NPHASE:2*NPHASE) + ENO_ELE_MATWEI_IN(CV_KLOC)*TOLD_ALL(:,cv_nodk_IN)
                    TGI_OUT(1+NPHASE:2*NPHASE)=TGI_OUT(1+NPHASE:2*NPHASE) + ENO_ELE_MATWEI_OUT(CV_KLOC)*TOLD_ALL(:,cv_nodk_OUT)
                end do
            end if


            IF(ENO_ALL_THREE) THEN ! Use all 3 to find TGI ENO value...

               IF( IS_CORNER_NOD_I .or. IS_CORNER_NOD_J ) THEN

                  INCOME_BOTH(1:NPHASE)         =INCOME(1:NPHASE)
                  INCOME_BOTH(1+NPHASE:2*NPHASE)=INCOMEOLD(1:NPHASE)

                  IF(IS_CORNER_NOD_I) THEN
                        TGI_NEI =INCOME_BOTH       * TGI_ELE + (1.0-INCOME_BOTH) * TGI_IN
                        TGI_NEI2=(1.0-INCOME_BOTH) * TGI_ELE + INCOME_BOTH       * TGI_IN
                    ELSE
                        TGI_NEI =INCOME_BOTH       * TGI_IN + (1.0-INCOME_BOTH) * TGI_ELE
                        TGI_NEI2=(1.0-INCOME_BOTH) * TGI_IN + INCOME_BOTH       * TGI_ELE
                    ENDIF
                    !
                    TGI_IN=TGI_NEI
                    ! reduce influence of downwind value (its needed as it oscillates without this)
                    TGI_OUT=RELAX_DOWN_WIND_2_CURRENT_ELE * TGI_ELE + (1.0-RELAX_DOWN_WIND_2_CURRENT_ELE) * TGI_NEI2
                ELSE
                    ! Upwind value...
                    TGI_NEI(1:NPHASE)         =INCOME(1:NPHASE   )*TGI_IN(1:NPHASE         ) + (1.0-INCOME(1:NPHASE))   *TGI_OUT(1:NPHASE)
                    TGI_NEI(1+NPHASE:2*NPHASE)=INCOMEOLD(1:NPHASE)*TGI_IN(1+NPHASE:2*NPHASE) + (1.0-INCOMEOLD(1:NPHASE))*TGI_OUT(1+NPHASE:2*NPHASE)
                    ! Downwind value...
                    TGI_NEI2(1:NPHASE)         =(1.0-INCOME(1:NPHASE)   )*TGI_IN(1:NPHASE)          + INCOME   (1:NPHASE)*TGI_OUT(1:NPHASE)
                    TGI_NEI2(1+NPHASE:2*NPHASE)=(1.0-INCOMEOLD(1:NPHASE))*TGI_IN(1+NPHASE:2*NPHASE) + INCOMEOLD(1:NPHASE)*TGI_OUT(1+NPHASE:2*NPHASE)
                    !
                    TGI_IN=TGI_NEI
                    ! reduce influence of downwind value (its needed as it oscillates without this)
                    TGI_OUT=RELAX_DOWN_WIND_2_CURRENT_ELE * TGI_ELE + (1.0-RELAX_DOWN_WIND_2_CURRENT_ELE) * TGI_NEI2
                ENDIF

                DO IPHASE2=1,NPHASE2
                    MIN_TGI=MIN(TGI_ELE(IPHASE2),TGI_IN(IPHASE2),TGI_OUT(IPHASE2))
                    MAX_TGI=MAX(TGI_ELE(IPHASE2),TGI_IN(IPHASE2),TGI_OUT(IPHASE2))
                    IF((TUP(IPHASE2)-MIN_TGI)*(TUP(IPHASE2)-MAX_TGI)>0) THEN
                        TGI(IPHASE2)=TUP(IPHASE2)
                    ELSE ! Choose the closest
                        IF(ABS(TUP(IPHASE2)-MIN_TGI)<ABS(TUP(IPHASE2)-MAX_TGI)) THEN
                            TGI(IPHASE2)=MIN_TGI
                        ELSE
                            TGI(IPHASE2)=MAX_TGI
                        ENDIF
                    ENDIF
                END DO
            ELSE ! Give an upwind bias (the Default)...
                TGI_NEI(1:NPHASE)=INCOME(1:NPHASE)*TGI_IN(1:NPHASE) + (1.0-INCOME(1:NPHASE))*TGI_OUT(1:NPHASE)
                TGI_NEI(1+NPHASE:2*NPHASE)=INCOMEOLD(1:NPHASE)*TGI_IN(1+NPHASE:2*NPHASE) + (1.0-INCOMEOLD(1:NPHASE))*TGI_OUT(1+NPHASE:2*NPHASE)
                ! Choose TGI that is closest to TUP...
                DO IPHASE2=1,NPHASE2

if (.true.) then

                    IF(  (TUP(IPHASE2)-TGI_ELE(IPHASE2))*(TUP(IPHASE2)-TGI_NEI(IPHASE2)) >0 ) THEN
                        TGI(IPHASE2)=TUP(IPHASE2)
                    ELSE ! Choose the closest
                        IF( ABS(TUP(IPHASE2)-TGI_ELE(IPHASE2)) < ABS(TUP(IPHASE2)-TGI_NEI(IPHASE2))  ) THEN
                            TGI(IPHASE2)=TGI_ELE(IPHASE2)
                        ELSE
                            TGI(IPHASE2)=TGI_NEI(IPHASE2)
                        ENDIF
                    ENDIF
else
                   TGI(IPHASE2) = min( TUP(IPHASE2), TGI_NEI(IPHASE2) )
end if

                END DO
            ENDIF

            ! Use ENO only where there is an oscillation as it can be a bit dissipative.
            TGI(:) = (1.0-W(:))*TGI(:) + W(:)*TGI_ELE(:)

        ENDIF ! ENDOF IF(DISTCONTINUOUS_METHOD.AND.(.NOT.BETWEEN_ELEMENTS).AND.FOR_DG_ONLY_BETWEEN_ELE) THEN else

        IPT=1
        CALL PACK_LOC( LIMF(:), TGI( 1:NPHASE ),    NPHASE, IPT, IGOT_T_PACK(:,1) ) ! T
        CALL PACK_LOC( LIMF(:), TGI( 1+NPHASE:2*NPHASE ), NPHASE, IPT, IGOT_T_PACK(:,2) ) ! TOLD_ALL

    END SUBROUTINE APPLY_ENO_2_T


    SUBROUTINE TRI_tet_LOCCORDS(Xpt, LOCCORDS,  &
         !     The 3 corners of the tri...
         X_CORNERS_ALL, NDIM,CV_NLOC)
      ! obtain the local coordinates LOCCORDS from a pt in or outside the tet/triangle Xpt
      ! with corner nodes X_CORNERS_ALL
      IMPLICIT NONE
      INTEGER, intent(in) :: NDIM,CV_NLOC
      REAL, dimension(NDIM), intent(in) :: Xpt
      REAL, dimension(NDIM+1), intent(inout) :: LOCCORDS
      REAL, dimension(NDIM,CV_NLOC), intent(in) :: X_CORNERS_ALL

      IF (NDIM==3) THEN
         CALL TRILOCCORDS(Xpt(1),Xpt(2),Xpt(3), &
              LOCCORDS(1),LOCCORDS(2),LOCCORDS(3),LOCCORDS(4),&
              !     The 4 corners of the tet...
              X_CORNERS_ALL(1,1),X_CORNERS_ALL(2,1),X_CORNERS_ALL(3,1),&
              X_CORNERS_ALL(1,2),X_CORNERS_ALL(2,2),X_CORNERS_ALL(3,2),&
              X_CORNERS_ALL(1,3),X_CORNERS_ALL(2,3),X_CORNERS_ALL(3,3),&
              X_CORNERS_ALL(1,4),X_CORNERS_ALL(2,4),X_CORNERS_ALL(3,4) )
      ELSE
         CALL TRILOCCORDS2D(Xpt(1),Xpt(2), &
              LOCCORDS(1),LOCCORDS(2),LOCCORDS(3),&
              !     The 3 corners of the tri...
              X_CORNERS_ALL(1,1),X_CORNERS_ALL(2,1),&
              X_CORNERS_ALL(1,2),X_CORNERS_ALL(2,2),&
              X_CORNERS_ALL(1,3),X_CORNERS_ALL(2,3) )
      END IF
      ! From  the local coordinates find the shape function value...
      RETURN
    END SUBROUTINE TRI_tet_LOCCORDS

        logical function has_anisotropic_diffusion(tracer)
        implicit none
            !Global variables
            type(tensor_field), intent(in) :: tracer
            !Local variables
            integer :: k, i, ndif, nphase
            character(len = option_path_len) :: option_path
            has_anisotropic_diffusion = .false.

            nphase = option_count("/material_phase")
            do i = 1, Nphase
            if (THERMAL) then
                option_path = "/material_phase["// int2str( i - 1 )//"]/phase_properties/tensor_field::Thermal_Conductivity/prescribed/value"
            else
                option_path = "/material_phase["// int2str( i - 1 )//"]/scalar_field::"//trim(tracer%name)//"/tensor_field::Diffusivity/prescribed/value"
            end if
            ndif = option_count(trim(option_path))
                do k =1, ndif
                if (have_option(trim(option_path)//"["// int2str( k - 1 )//"]/anisotropic_asymmetric")) &
                    has_anisotropic_diffusion = .true.
                    if (have_option(trim(option_path)//"["// int2str( k - 1 )//"]/anisotropic_symmetric")) &
                    has_anisotropic_diffusion = .true.
                end do
            end do
        end function
        !---------------------------------------------------------------------------
        !> @author Chris Pain, Pablo Salinas
        !> @brief Computes the flux between CVs
        !---------------------------------------------------------------------------
        SUBROUTINE GET_INT_T_DEN_new( LIMF )
            !================= ESTIMATE THE FACE VALUE OF THE SUB-CV ===============
            IMPLICIT NONE
            ! Calculate T and DEN on the CV face at quadrature point GI.
            REAL, DIMENSION ( NFIELD), intent( inout ) :: LIMF
            !   REAL, DIMENSION( : ), intent( in ) :: TUPWIND_MAT, DENUPWIND_MAT
            !   REAL, DIMENSION( : ), intent( in ) :: T2UPWIND_MAT
            ! Local variables
            ! If UPWIND then use upwind flux between elements else use central.
            ! If HI_ORDER_HALF then use high order interpolation when around
            ! a volume frac of 0.5 and gradually apply limiting near 0 and 1.
            LOGICAL :: DOWNWIND_EXTRAP ! Extrapolate a downwind value for interface tracking.
            ! Scaling to reduce the downwind bias(=1downwind, =0central)
            LOGICAL, PARAMETER :: SCALE_DOWN_WIND = .true.
            ! Non-linear Petrov-Galerkin option for interface tracking...
            ! =4 is anisotropic downwind diffusion based on a projected 1D system (1st recommend)
            ! =0 is anisotropic downwind diffusion based on a velocity projection like SUPG
            ! (2nd recommend, most compressive)
            ! =2 is isotropic downwind diffusion  (3rd recommend,least compressive)
            ! =5 is isotropic downwind diffusion with magnitude of =0 option.
            ! In tests they all produce similar results.
            !      INTEGER, PARAMETER :: NON_LIN_PETROV_INTERFACE = 5
            INTEGER, PARAMETER :: NON_LIN_PETROV_INTERFACE = 3
            INTEGER, PARAMETER :: UCOMPRESSIVE_version = 1
            real, parameter :: tolerance = 1.e-10
            LOGICAL :: NOLIMI
            INTEGER :: CV_KLOC, &
                CV_SKLOC, IDIM
            INTEGER :: IFIELD

            real :: CONVECTION_ADVECTION_COEFF = 1.0 !default behaviour = 1.0
            real :: CAcoeff = 0.0, NRBC2
            logical :: ULTRA_COMPRESSIVE = .false.
            ! No limiting if CV_DISOPT is 6 or 7  (why not just define limt=femt and skip to assembly?)
            NOLIMI = ( INT( CV_DISOPT / 2 ) == 3 )
            ! Make a guess at the CV face value of advected field variable and density
            ! (Depends on discetisation option, CV_DISOPT)
            UBCZERO=1.0 !-ao
            SELECT CASE( CV_DISOPT / 2 )
                !    CASE( 0 ) ! First-order upwinding is achived through the limiting
                !       FEMFGI     = FVF
                CASE( 1 ) ! Central differencing [Trapezoidal rule (2 OR 3)]
                    FEMFGI     = 0.5 * ( LOC_F( :, CV_ILOC ) + LOC_F( :, CV_JLOC ) )
                CASE DEFAULT ! Finite element approximation (4 OR 5)(6 or 7)(8 or 9)
                    FEMFGI     = 0.0
                    Conditional_CV_DISOPT_ELE2: IF ( on_domain_boundary ) THEN
                        ! Is on boundary of the domain
                        DO IFIELD=1,NFIELD
                            IF ( SELE_LOC_WIC_F_BC(IFIELD) /= WIC_T_BC_DIRICHLET ) THEN ! Don't apply a Dirichlet bc
                                LIMF(IFIELD)    = LOC_F( IFIELD, CV_ILOC )
                            ELSE
                                LIMF(IFIELD)    = (1.-F_INCOME(IFIELD))*LOC_F( IFIELD, CV_ILOC )   + F_INCOME(IFIELD)*  SLOC_SUF_F_BC( IFIELD,  CV_SILOC)
                            END IF
                        END DO ! END OF DO IFIELD=1,NFIELD
                    ELSE Conditional_CV_DISOPT_ELE2
                        ! Extrapolate a downwind value for interface tracking.
                        DOWNWIND_EXTRAP = ( cv_disopt>=8 )
                        if (.not. is_porous_media) then
                            DO IFIELD=1,NFIELD
                                IF( DOWNWIND_EXTRAP_INDIVIDUAL(IFIELD)  ) THEN
                                    courant_or_minus_one_new(IFIELD) = abs ( dt * F_ndotq(IFIELD) / hdc )
                                    int_XI_LIMIT(IFIELD)=MAX(1./max(tolerance,(3.*courant_or_minus_one_new(IFIELD))),2.0)
                                else
                                    courant_or_minus_one_new(IFIELD) = -1.0
                                    int_XI_LIMIT(IFIELD) = 2.0
                                end if
                            END DO
                        end if
                        IF( .not. between_elements ) THEN
                            if (.not. is_porous_media) then
                                RSCALE  = 1.0 ! Scaling to reduce the downwind bias(=1downwind, =0central)
                                IF ( SCALE_DOWN_WIND ) THEN
                                    IF ( DOWNWIND_EXTRAP  ) THEN
                                        DO IFIELD=1,MIN(2*Mdims%nphase,NFIELD)
                                            DO IDIM=1,Mdims%ndim
                                                FXGI_ALL(IDIM,IFIELD) = dot_product(FSdevFuns%NX_ALL(IDIM, : , GI ) , LOC_FEMF(IFIELD,:))
                                            END DO
                                            !FEMFGI(IFIELD) = dot_product( CV_funs%scvfen( : , GI ), LOC_FEMF(IFIELD,:)  )
                                            DO IDIM=1,Mdims%ndim
                                                int_UDGI_ALL(IDIM,IFIELD) = dot_product(CV_funs%sufen( : , GI ) , LOC_UF(IDIM,IFIELD, :) )
                                            END DO
                                        END DO
                                        IF ( NON_LIN_PETROV_INTERFACE == 0 ) THEN ! NOT Petrov-Galerkin for interface capturing...
                                            ! no cosine rule :
                                            DO IFIELD=1,MIN(2*Mdims%nphase,NFIELD) ! It should be Mdims%nphase because interface tracking only applied to the 1st set of fields.
                                                RSCALE(IFIELD) = 1.0 / PTOLFUN( SQRT( SUM( int_UDGI_ALL(:,IFIELD)**2)   ) )
                                                DO IDIM = 1, Mdims%ndim
                                                    VEC_VEL2(IDIM,IFIELD) = SUM( FSdevFuns%INV_JAC(IDIM, 1:Mdims%ndim, GI) * int_UDGI_ALL(1:Mdims%ndim,IFIELD) )
                                                END DO
                                                ! normalize the velocity in here:
                                                ELE_LENGTH_SCALE(IFIELD) = 0.5 * SQRT( SUM(int_UDGI_ALL(:,IFIELD)**2) ) / PTOLFUN( SUM( VEC_VEL2(:,IFIELD)**2 ) )
                                                ! For discontinuous elements half the length scale...
                                                IF(DISTCONTINUOUS_METHOD) ELE_LENGTH_SCALE(IFIELD)=0.5*ELE_LENGTH_SCALE(IFIELD)
                                                ! For quadratic elements...
                                                IF( QUAD_ELEMENTS ) ELE_LENGTH_SCALE(IFIELD)=0.5*ELE_LENGTH_SCALE(IFIELD)
                                            END DO
                                        ELSE ! Interface capturing...
                                            CONVECTION_ADVECTION_COEFF = Mdisopt%compcoeff
                                            DO IFIELD=1,MIN(2*Mdims%nphase,NFIELD) ! It should be Mdims%nphase because interface tracking only applied to the 1st set of fields.
                                                U_DOT_GRADF_GI(IFIELD) = SUM( int_UDGI_ALL(:,IFIELD)*FXGI_ALL(:,IFIELD)  )
                                                IF ( NON_LIN_PETROV_INTERFACE == 5 ) THEN
                                                    COEF(IFIELD) = 1.0 / PTOLFUN( SQRT( SUM(FXGI_ALL(IFIELD,:)**2)   ) )
                                                ELSE
                                                    COEF(IFIELD) = U_DOT_GRADF_GI(IFIELD) / PTOLFUN( SUM( FXGI_ALL(:,IFIELD)**2 )  )
                                                END IF
                                                A_STAR_F(IFIELD) = 0.0
                                                A_STAR_X_ALL(:,IFIELD) = COEF(IFIELD) * FXGI_ALL(:,IFIELD)
                                                RESIDGI(IFIELD) = SQRT ( SUM( int_UDGI_ALL(:,IFIELD)**2 )  ) / HDC !HDC is the distance between the nodes
                                                VEC_VEL2(1:Mdims%ndim,IFIELD) = matmul( FSdevFuns%INV_JAC(:,:,GI), A_STAR_X_ALL(1:Mdims%ndim,IFIELD) )
                                                ! Needs 0.25 for quadratic elements...Chris
                                                P_STAR(IFIELD) = 0.5 * HDC / PTOLFUN( SQRT( SUM( A_STAR_X_ALL(:,IFIELD)**2 )))
                                                !                                      IF( QUAD_ELEMENTS ) P_STAR(IFIELD) = 0.5 * P_STAR(IFIELD)
                                                select case (NON_LIN_PETROV_INTERFACE)
                                                    case ( 1 )     ! standard approach
                                                        DIFF_COEF(IFIELD) = COEF(IFIELD) * P_STAR(IFIELD) * RESIDGI(IFIELD)
                                                    case ( 2 )     ! standard approach making it +ve
                                                        DIFF_COEF(IFIELD) = MAX( 0.0, COEF(IFIELD) * P_STAR(IFIELD) * RESIDGI(IFIELD) )
                                                    case ( 3 )     ! residual squared approach
                                                        DIFF_COEF(IFIELD) = P_STAR(IFIELD) * RESIDGI(IFIELD)**2 / PTOLFUN( SUM(FXGI_ALL(:,IFIELD)**2)  )
                                                    case ( 4 )     ! anisotropic diffusion in the A* direction.
                                                        COEF2(IFIELD) =  SUM( CVNORMX_ALL(:,GI)*A_STAR_X_ALL(:,IFIELD) )
                                                    case ( 6 )     ! accurate...
                                                        P_STAR(IFIELD)=0.5/PTOLFUN( maxval(abs(VEC_VEL2(1:Mdims%ndim,IFIELD)))  )
                                                        IF( QUAD_ELEMENTS ) P_STAR(IFIELD) = 0.5 * P_STAR(IFIELD)
                                                        RESIDGI(IFIELD)=SUM( int_UDGI_ALL(:,IFIELD)*FSdevFuns%NX_ALL( :, CV_KLOC, GI ) )
                                                        DIFF_COEF(IFIELD) = P_STAR(IFIELD) * RESIDGI(IFIELD)**2 / PTOLFUN( SUM(FXGI_ALL(:,IFIELD)**2)  )
                                                    case ( 7 )     ! accurate (could be positive or negative)...
                                                        P_STAR(IFIELD)=0.5/PTOLFUN( maxval(abs(VEC_VEL2(1:Mdims%ndim,IFIELD)))  )
                                                        IF( QUAD_ELEMENTS ) P_STAR(IFIELD) = 0.5 * P_STAR(IFIELD)
                                                        RESIDGI(IFIELD)=SUM( int_UDGI_ALL(:,IFIELD)*FSdevFuns%NX_ALL( :, CV_KLOC, GI ) )
                                                        DIFF_COEF(IFIELD) = P_STAR(IFIELD) * RESIDGI(IFIELD)*SUM(CVNORMX_ALL(:,GI)*int_UDGI_ALL(:,IFIELD)) * ((LOC_F( IFIELD, CV_JLOC )-LOC_F( IFIELD, CV_ILOC ))/hdc) &
                                                            / PTOLFUN( SUM(FXGI_ALL(:,IFIELD)**2)  )
                                                    case ( 8 )     ! accurate (force to be positive)...
                                                        P_STAR(IFIELD)=0.5/PTOLFUN( maxval(abs(VEC_VEL2(1:Mdims%ndim,IFIELD)))  )
                                                        IF( QUAD_ELEMENTS ) P_STAR(IFIELD) = 0.5 * P_STAR(IFIELD)
                                                        RESIDGI(IFIELD)=SUM( int_UDGI_ALL(:,IFIELD)*FSdevFuns%NX_ALL( :, CV_KLOC, GI ) )
                                                        DIFF_COEF(IFIELD) = P_STAR(IFIELD) * RESIDGI(IFIELD)*SUM(CVNORMX_ALL(:,GI)*int_UDGI_ALL(:,IFIELD)) * ((LOC_F( IFIELD, CV_JLOC )-LOC_F( IFIELD, CV_ILOC ))/hdc) &
                                                            / PTOLFUN( SUM(FXGI_ALL(:,IFIELD)**2)  )
                                                        DIFF_COEF(IFIELD) = abs(   DIFF_COEF(IFIELD)  )
                                                    case ( 9 )     ! accurate (simplified residual squared)...
                                                        P_STAR(IFIELD)=0.5/PTOLFUN( maxval(abs(VEC_VEL2(1:Mdims%ndim,IFIELD)))  )
                                                        IF( QUAD_ELEMENTS ) P_STAR(IFIELD) = 0.5 * P_STAR(IFIELD)
                                                        RESIDGI(IFIELD)=SUM( int_UDGI_ALL(:,IFIELD)*FSdevFuns%NX_ALL( :, CV_KLOC, GI ) )
                                                        DIFF_COEF(IFIELD) = P_STAR(IFIELD) * (SUM(CVNORMX_ALL(:,GI)*int_UDGI_ALL(:,IFIELD)) * ((LOC_F( IFIELD, CV_JLOC )-LOC_F( IFIELD, CV_ILOC ))/hdc))**2 &
                                                            / PTOLFUN( SUM(FXGI_ALL(:,IFIELD)**2)  )
                                                    case default   ! isotropic diffusion with u magnitide
                                                        DIFF_COEF(IFIELD) = SQRT( SUM( int_UDGI_ALL(:,IFIELD)**2 )) * P_STAR(IFIELD)
                                                END select
                                                ! Make the diffusion coefficient negative (compressive)
                                                DIFF_COEF(IFIELD) = -DIFF_COEF(IFIELD)*CONVECTION_ADVECTION_COEFF
                                                RSCALE(IFIELD) = 1. / TOLFUN( SUM(CVNORMX_ALL(:,GI)*int_UDGI_ALL(:,IFIELD))   )
                                            END DO ! END OF DO IFIELD=1,NFIELD
                                        END IF ! Petrov-Galerkin end of IF(NON_LIN_PETROV_INTERFACE==0) THEN
                                    END IF ! DOWNWIND_EXTRAP
                                END IF ! SCALE_DOWN_WIND
                                FEMFGI=0.0
                                DO IFIELD=1,NFIELD ! Only perform this loop for the 1st field which is the interface tracking field...
                                    IF( DOWNWIND_EXTRAP_INDIVIDUAL(IFIELD)  ) THEN ! Extrapolate to the downwind value...
                                        DO CV_KLOC = 1, Mdims%cv_nloc
                                            IF ( NON_LIN_PETROV_INTERFACE.NE.0 ) THEN
                                                IF ( NON_LIN_PETROV_INTERFACE == 4 ) THEN ! anisotropic diffusion...
                                                    RGRAY(IFIELD) = RSCALE(IFIELD) * COEF2(IFIELD) * P_STAR(IFIELD) * SUM( int_UDGI_ALL(:,IFIELD)*FSdevFuns%NX_ALL( :, CV_KLOC, GI ) )
                                                ELSE
                                                    RGRAY(IFIELD) = - DIFF_COEF(IFIELD) * RSCALE(IFIELD) * SUM( CVNORMX_ALL(:,GI)*FSdevFuns%NX_ALL( :, CV_KLOC, GI )  )
                                                END IF
                                            ELSE
                                                RGRAY(IFIELD) = RSCALE(IFIELD) * ELE_LENGTH_SCALE(IFIELD) * SUM( int_UDGI_ALL(:,IFIELD)*SdevFuns%NX_ALL( :, CV_KLOC, GI ) )
                                            END IF
                                            FEMFGI(IFIELD)    = FEMFGI(IFIELD)     +  (CV_funs%scvfen( CV_KLOC, GI ) + RGRAY(IFIELD))   * LOC_FEMF( IFIELD, CV_KLOC)
                                        END DO ! ENDOF DO CV_KLOC = 1, Mdims%cv_nloc
                                    ELSE
                                        DO CV_KLOC = 1, Mdims%cv_nloc
                                            FEMFGI(IFIELD)    = FEMFGI(IFIELD)     +  CV_funs%scvfen( CV_KLOC, GI ) * LOC_FEMF( IFIELD, CV_KLOC)
                                        END DO ! ENDOF DO CV_KLOC = 1, Mdims%cv_nloc
                                    !                              FEMFGI     = 0.5 * ( LOC_F( :, CV_ILOC ) + LOC_F( :, CV_JLOC ) )
                                    END IF
                                END DO ! ENDOF DO IFIELD=1,Mdims%nphase
                            else !For porous media obtain field at GI point
                                FEMFGI = 0.
                                forall (IFIELD = 1:nfield, CV_KLOC = 1:Mdims%cv_nloc)
                                    FEMFGI(IFIELD) = FEMFGI(IFIELD) + CV_funs%scvfen(CV_KLOC,GI)* LOC_FEMF(IFIELD, CV_KLOC)
                                end forall
                            end if
                        ELSE  ! END OF IF( .not. between_elements ) THEN  ---DG saturation across elements
                            FEMFGI_CENT  = 0.0
                            FEMFGI_UP    = 0.0
                            DO CV_SKLOC = 1, Mdims%cv_snloc
                                ! Central for DG...
                                FEMFGI_CENT  = FEMFGI_CENT  +  SHAPE_CV_SNL( CV_SKLOC ) * 0.5 * ( SLOC_FEMF( :, CV_SKLOC ) &
                                    + SLOC2_FEMF( :, CV_SKLOC )    )
                                ! Standard DG upwinding...
                                FEMFGI_UP  = FEMFGI_UP  +  SHAPE_CV_SNL( CV_SKLOC ) * ( SLOC2_FEMF( :, CV_SKLOC)  &
                                    * F_INCOME  + SLOC_FEMF( :, CV_SKLOC) * ( 1. - F_INCOME  ) )
                            END DO
                            DO IFIELD=1,NFIELD
                                IF( DOWNWIND_EXTRAP_INDIVIDUAL(IFIELD)  ) THEN ! Extrapolate to the downwind value...
                                    FEMFGI(IFIELD) = FEMFGI_CENT(IFIELD)
                                ELSE
                                    FEMFGI(IFIELD) = FEMFGI_UP(IFIELD)

                                ENDIF
                            END DO
                        ENDIF ! ENDOF IF( ( ELE2 == 0 ) .OR. ( ELE2 == ELE ) ) THEN ELSE
                        if (.not. is_porous_media) then !Ultra compression unnecessary for porous media
                            !! ultra compressive operations - C Pain and A Obeysekara
                            ULTRA_COMPRESSIVE = Mdisopt%compopt
                            if(ULTRA_COMPRESSIVE) then  !! use ultra-compression of interfaces
                            CAcoeff=Mdisopt%compoptval !! this coefficient says how ultra-compressive we need to be (default=0.0, very)
                            !  (CAcoeff of 0.5 is a good in-between)

                            UBCZERO =1.0-F_INCOME  !-ao method (1)
                            if(BCZERO(1) >= 0.0) NRBC2 = BCZERO(1) !!method (2)

                                select case(UCOMPRESSIVE_version) !! case 1 is the newest and most compressive, so is case 2, case 3 is not compressive at all - 051119
                                case (1) !! compressive new default - 0411149
                                FUPWIND_IN  = CAcoeff*FUPWIND_IN  + (1.0-CAcoeff)*MAX(0.0, MIN(1.0, F_CV_NODI  + 2.*(F_CV_NODJ -F_CV_NODI )))
                                FUPWIND_OUT  = CAcoeff*FUPWIND_OUT  + (1.0-CAcoeff)*MAX(0.0, MIN(1.0, F_CV_NODJ  + 2.*(F_CV_NODI -F_CV_NODJ )))
                                ! FUPWIND_IN  = NRBC2*FUPWIND_IN  !!051119
                                ! FUPWIND_OUT  = NRBC2*FUPWIND_OUT
                                FUPWIND_IN  = UBCZERO *FUPWIND_IN  !!061119 this seems to work
                                FUPWIND_OUT  =  UBCZERO *FUPWIND_OUT
                                case (2)!! COMPRESSIVE - older version (october 2019)
                                FUPWIND_IN  = CAcoeff*FUPWIND_IN  + (1.0-CAcoeff)*MAX(0.0, MIN(1.0, sign(1.0, F_CV_NODJ -F_CV_NODI )))
                                FUPWIND_OUT  = CAcoeff*FUPWIND_OUT  + (1.0-CAcoeff)*MAX(0.0, MIN(1.0, sign(1.0, F_CV_NODI -F_CV_NODJ )))
                                case (3) !! more dispersive (october 2019)
                                FUPWIND_IN   = CAcoeff*FUPWIND_IN   +(1.0-CAcoeff)*MAX(0.0, MIN(1.0, sign(1.0, FEMFGI -F_CV_NODI )))
                                FUPWIND_OUT  = CAcoeff*FUPWIND_OUT  +(1.0-CAcoeff)*MAX(0.0, MIN(1.0, sign(1.0, FEMFGI -F_CV_NODJ )))
                                case (4) !! also doesnt work
                                FUPWIND_IN  = CAcoeff*FUPWIND_IN  + (1.0-CAcoeff)*MAX(0.0, MIN(1.0, FEMFGI  + 3.*(FEMFGI -F_CV_NODI )))
                                FUPWIND_OUT  = CAcoeff*FUPWIND_OUT  + (1.0-CAcoeff)*MAX(0.0, MIN(1.0, FEMFGI  + 3.*(FEMFGI -F_CV_NODJ )))
                                end select

                            end if
                        end if
                      !Only compute limited value if the field is not constant in the region
                      if ( maxval(abs(F_CV_NODI - F_CV_NODJ)/VTOLFUN(F_CV_NODI)) > RM8) then
                        CALL ONVDLIM_ANO_MANY( NFIELD, &
                            LIMF , FEMFGI , F_INCOME , &
                            F_CV_NODI , F_CV_NODJ ,int_XI_LIMIT ,  &
                            FUPWIND_IN , FUPWIND_OUT  , &
                            DENOIN, CTILIN, DENOOU, CTILOU, FTILIN, FTILOU)
                      else !if not just get one value as it is constant
                        LIMF = F_CV_NODI
                      end if

                    ENDIF Conditional_CV_DISOPT_ELE2



            END SELECT
            RETURN
        END SUBROUTINE GET_INT_T_DEN_NEW


        !---------------------------------------------------------------------------
        !> @author Chris Pain, Pablo Salinas, Lluis Via-Estrem, Asiri Obeysekara
        !> @brief Computes the flux between CVs
        !---------------------------------------------------------------------------
        SUBROUTINE GET_INT_VEL_ORIG_NEW( NDOTQNEW, NDOTQ, INCOME, &
            LOC_T_I, LOC_T_J, LOC_DEN_I, LOC_DEN_J, &
            LOC_NU, LOC2_NU, NUGI_ALL, &
            UGI_COEF_ELE_ALL, UGI_COEF_ELE2_ALL,not_OLD_VEL)
            ! Calculate NDOTQ and INCOME on the CV boundary at quadrature pt GI.
            IMPLICIT NONE
            REAL, DIMENSION( : ), intent( inout ) :: NDOTQ, INCOME, NDOTQNEW
            REAL, DIMENSION( :, : ), intent( inout ) :: NUGI_ALL
            REAL, DIMENSION( : ), intent( in ) :: LOC_T_I, LOC_T_J, LOC_DEN_I, LOC_DEN_J
            REAL, DIMENSION( :, :, : ), intent( in ) :: LOC_NU, LOC2_NU
            REAL, DIMENSION( :, :, : ), intent( inout ) :: UGI_COEF_ELE_ALL, UGI_COEF_ELE2_ALL
            logical, intent(in) :: not_OLD_VEL
            ! Local variables
            INTEGER :: U_KLOC,U_KLOC2,U_SKLOC
            ! Local variable for indirect addressing
            INTEGER :: IPHASE, IDIM
            ! coefficients for this element ELE
            UGI_COEF_ELE_ALL = 0.0
            ! coefficients for this element ELE2
            UGI_COEF_ELE2_ALL = 0.0
            !    Conditional_SELE: IF( SELE /= 0 ) THEN ! On the boundary of the domain.
            Conditional_SELE: IF( on_domain_boundary ) THEN ! On the boundary of the domain.
                DO IPHASE = 1, final_phase
                    IF( WIC_U_BC_ALL( 1, IPHASE, SELE) /= WIC_U_BC_DIRICHLET ) THEN ! velocity free boundary
                        UDGI_ALL(:, IPHASE) = 0.0
                        DO U_KLOC = 1, Mdims%u_nloc
                            UDGI_ALL(:, IPHASE) = UDGI_ALL(:, IPHASE) + CV_funs%sufen( U_KLOC, GI ) * LOC_NU( :, IPHASE, U_KLOC )
                            UGI_COEF_ELE_ALL(:, IPHASE, U_KLOC) = 1.0
                        END DO
                    ELSE ! Specified vel bc.
                        UDGI_ALL(:, IPHASE) = 0.0
                        DO U_SKLOC = 1, Mdims%u_snloc
                            U_KLOC = U_SLOC2LOC( U_SKLOC )
                            UDGI_ALL(:, IPHASE) = UDGI_ALL(:, IPHASE) + CV_funs%sufen( U_KLOC, GI ) * SUF_U_BC_ALL(:, IPHASE, Mdims%u_snloc* (SELE-1) + U_SKLOC )
                            UGI_COEF_ELE_ALL(:, IPHASE, U_KLOC) = 0.0
                        END DO
                    END IF
                END DO
            ELSE ! Conditional_SELE. Not on the boundary of the domain.
                UDGI_ALL = 0.0
                DO U_KLOC = 1, Mdims%u_nloc
                    UDGI_ALL = UDGI_ALL + CV_funs%sufen( U_KLOC, GI ) * LOC_NU( :, :, U_KLOC )
                    UGI_COEF_ELE_ALL(:, :, U_KLOC) = 1.0
                END DO
                !       Conditional_ELE2: IF( ELE2 /= 0 ) THEN
                Conditional_ELE2: IF( between_elements ) THEN
                    UDGI2_ALL = 0.0
                    DO U_SKLOC = 1, Mdims%u_snloc
                        U_KLOC = U_SLOC2LOC(U_SKLOC)
                        U_KLOC2 = U_OTHER_LOC( U_KLOC )
                        !          DO U_KLOC = 1, Mdims%u_nloc
                        !             U_KLOC2 = U_OTHER_LOC( U_KLOC )
                        !             IF ( U_KLOC2 /= 0 ) THEN ! MAKE SURE WE DONT NEED THIS...
                        UDGI2_ALL = UDGI2_ALL + CV_funs%sufen( U_KLOC, GI ) * LOC2_NU(:, :, U_KLOC)
                        UGI_COEF_ELE2_ALL( :, :, U_KLOC2) = 1.0
                    !             ENDIF
                    END DO
                    IF( ABS( CV_DG_VEL_INT_OPT ) == 1 ) THEN
                        DT_I=1.0
                        DT_J=1.0
                    ELSE IF( ABS(CV_DG_VEL_INT_OPT ) == 2) THEN
                        DT_I=MAX(1.E-2,LOC_T_I)
                        DT_J=MAX(1.E-2,LOC_T_J)
                    ELSE IF( ABS(CV_DG_VEL_INT_OPT ) == 3) THEN
                        DT_I=LOC_DEN_I*LOC_T_I
                        DT_J=LOC_DEN_J*LOC_T_J
                    ENDIF
                    DO IPHASE = 1, final_phase
                        UDGI_INT_ALL(:,IPHASE) = (DT_I(IPHASE) * UDGI_ALL(:,IPHASE) + DT_J(IPHASE) * UDGI2_ALL(:, IPHASE)) &
                            / (DT_I(IPHASE) + DT_J(IPHASE))
                        IF( CV_DG_VEL_INT_OPT < 0 ) THEN
                            NDOTQ_INT(IPHASE) = DOT_PRODUCT( CVNORMX_ALL(:, GI), UDGI_INT_ALL( :, IPHASE ) )
                            IF( NDOTQ_INT(IPHASE) <= 0.0 ) THEN  !Incoming
                                !   DT_I=1.0
                                DT_J(IPHASE)=DT_I(IPHASE)+DT_J(IPHASE)
                            ELSE
                                DT_I(IPHASE)=DT_I(IPHASE)+DT_J(IPHASE)
                            !   DT_J=1.0
                            ENDIF
                            UDGI_INT_ALL(:,IPHASE) = (DT_I(IPHASE) * UDGI_ALL(:,IPHASE) + &
                                DT_J(IPHASE) * UDGI2_ALL(:, IPHASE)) / (DT_I(IPHASE) + DT_J(IPHASE))
                        ENDIF
                        UDGI_ALL( :, IPHASE ) = UDGI_INT_ALL( :, IPHASE )
                        UGI_COEF_ELE_ALL(:,IPHASE,:)=DT_I(IPHASE) * UGI_COEF_ELE_ALL(:,IPHASE,:) &
                            /(DT_I(IPHASE) + DT_J(IPHASE))
                        UGI_COEF_ELE2_ALL(:,IPHASE,:)=DT_J(IPHASE) * UGI_COEF_ELE2_ALL(:,IPHASE,:) &
                            /(DT_I(IPHASE) + DT_J(IPHASE))
                    END DO
                ENDIF Conditional_ELE2
            ENDIF Conditional_SELE
            NDOTQ =  MATMUL( CVNORMX_ALL(:, GI), UDGI_ALL)
            ! Define whether flux is incoming or outgoing, depending on direction of flow
            INCOME = 0.5*( 1. + SIGN(1.0, -NDOTQ) )
            !Calculate velocity velocity
            do iphase = 1, final_phase
                NUGI_ALL(:, IPHASE) = matmul(LOC_NU( :, IPHASE, : ), CV_funs%sufen( :, GI ))
            end do
            IF( between_elements ) THEN
                ! Reduce by half and take the other half from the other side of element...
                do iphase = 1, final_phase
                    NUGI_ALL(:, IPHASE) = 0.5*NUGI_ALL(:, IPHASE) + 0.5*matmul(LOC2_NU( :, IPHASE, : ), CV_funs%sufen( :, GI ))
                end do
            end if
            ! Calculate NDOTQNEW from NDOTQ
            if (not_OLD_VEL) then
                do iphase = 1, final_phase
                    NDOTQNEW(iphase) = NDOTQ(iphase) + dot_product(matmul( CVNORMX_ALL(:, GI), UGI_COEF_ELE_ALL(:, iphase,:)*&
                        ( LOC_U(:,iphase,:)-LOC_NU(:,iphase,:))), CV_funs%sufen( :, GI ))
                end do
                IF( between_elements ) THEN
                    ! We have a discontinuity between elements so integrate along the face...
                    DO U_SKLOC = 1, Mdims%u_snloc
                        U_KLOC = U_SLOC2LOC(U_SKLOC)
                        U_KLOC2 = U_OTHER_LOC( U_KLOC )
                        DO IDIM = 1, Mdims%ndim
                            NDOTQNEW=NDOTQNEW + CV_funs%sufen( U_KLOC, GI ) * UGI_COEF_ELE2_ALL(IDIM, :,U_KLOC2) &
                                * ( LOC2_U(IDIM,:, U_KLOC ) - LOC2_NU(IDIM,:,U_KLOC ) ) * CVNORMX_ALL(IDIM, GI)
                        END DO
                    END DO
                END IF
            end if
            RETURN
        END SUBROUTINE GET_INT_VEL_ORIG_NEW
        !---------------------------------------------------------------------------
        !> @author Chris Pain, Pablo Salinas
        !> @brief Computes the flux between CVs for porous media. NDOTQNEW contains the fluxes for a given gauss integration point
        !---------------------------------------------------------------------------
        SUBROUTINE GET_INT_VEL_POROUS_VEL(NDOTQNEW, NDOTQ, INCOME, &
            LOC_T_J, LOC_FEMT, &
            LOC_NU, LOC2_NU, SLOC_NU, &
            UGI_COEF_ELE_ALL, UGI_COEF_ELE2_ALL, &
            I_adv_coef, I_adv_coef_grad, &
            J_adv_coef, J_adv_coef_grad, &
            I_inv_adv_coef, J_inv_adv_coef, &
            UDGI_ALL,MASS_CV_I, MASS_CV_J, &
            TUPWIND_IN, TUPWIND_OUT, &
            not_OLD_VEL)
            !================= ESTIMATE THE FACE VALUE OF THE SUB-CV ===
            ! Calculate NDOTQ and INCOME on the CV boundary at quadrature pt GI.
            ! it assumes a compact_overlapping decomposition approach for velocity.
            IMPLICIT NONE
            REAL, DIMENSION( : ), intent( inout ) :: NDOTQNEW, NDOTQ, INCOME
            REAL, DIMENSION( : ), intent( in ) :: LOC_T_J
            REAL, DIMENSION( :, : ), intent( in ) :: LOC_FEMT
            REAL, DIMENSION( :, :, : ), intent( in ) ::  LOC_NU, LOC2_NU, SLOC_NU
            REAL, DIMENSION( :, :, : ), intent( inout ) :: UGI_COEF_ELE_ALL, UGI_COEF_ELE2_ALL!This is for the continuity equation, so we convert V into u
            REAL, DIMENSION( : ), intent( in ) :: I_adv_coef, I_adv_coef_grad, &
                J_adv_coef, J_adv_coef_grad, I_inv_adv_coef, J_inv_adv_coef
            REAL, DIMENSION( :, :  ), intent( inout ) :: UDGI_ALL
            REAL, intent( in ) :: MASS_CV_I, MASS_CV_J
            REAL, DIMENSION( : ), intent( in ) :: TUPWIND_IN, TUPWIND_OUT!(nphase)
            logical, intent(in) :: not_OLD_VEL
            logical :: cfs_here

            UGI_COEF_ELE_ALL=0.0 ; UGI_COEF_ELE2_ALL=0.0
            cfs_here = not_OLD_VEL .and. ( cfs_store .or. cfs_reuse )
            if ( cfs_here ) cfs_here = ( GLOBAL_FACE >= 1 ) .and. ( GLOBAL_FACE <= size( cty_face_side, 2 ) )
            Conditional_SELE: IF( on_domain_boundary ) THEN ! On the boundary of the domain.
                !Initialize variables
                if (not_OLD_VEL) then
                    forall (iv_iphase = 1:final_phase, iv_idim = 1:Mdims%ndim)
                        ROW_SUM_INV_VI(iv_idim,iv_iphase)=I_inv_adv_coef (iv_iphase) * SUM(perm%val(iv_idim,:,ele))
                    end forall
                end if
                IF( WIC_P_BC_ALL( 1, 1, SELE) == WIC_P_BC_DIRICHLET ) THEN ! Pressure boundary condition
                  DO iv_iphase = 1,final_phase
                        !(vel * shape_functions)/sigma
                        if (is_P0DGP1) then
                            UDGI_ALL(:, iv_iphase) = I_inv_adv_coef (iv_iphase)* matmul(perm%val(:,:,ele),&
                                LOC_NU( :, iv_iphase, 1 ) )
                        else
                            UDGI_ALL(:, iv_iphase) = I_inv_adv_coef (iv_iphase)* matmul(perm%val(:,:,ele),&
                                matmul(LOC_NU( :, iv_iphase, : ), CV_funs%sufen( :, GI )))
                        end if
                        ! Here we assume that sigma_out/sigma_in is a diagonal matrix
                        ! which effectively assumes that the anisotropy just inside the domain
                        ! is the same as just outside the domain.
                        ! Multiply by a normalized sigma tensor so that we use the
                        ! sigma from just outside the boundary:
                        DO iv_cv_skloc = 1, Mdims%cv_snloc
                            iv_cv_kloc = CV_SLOC2LOC( iv_cv_skloc )
                            IF(iv_cv_kloc==CV_ILOC) THEN
                                iv_cv_snodk = ( SELE - 1 ) * Mdims%cv_snloc + iv_cv_skloc
                                iv_cv_snodk_IPHA = iv_cv_snodk + ( iv_iphase - 1 ) * Mdims%stotel*Mdims%cv_snloc
                                iv_SUF_SIG_DIAGTEN_BC_GI( 1:Mdims%ndim ) = SUF_SIG_DIAGTEN_BC( iv_cv_snodk_IPHA, 1:Mdims%ndim )
                                exit
                            ENDIF
                        END DO
                        ! Only modify boundary velocity for incoming velocity...
                        iv_incomming_flow = DOT_PRODUCT(UDGI_ALL(:, iv_iphase), CVNORMX_ALL(:, GI)) < 0.0
                        if ( cfs_here ) then
                            if ( cfs_store ) then
                                cty_face_side( iv_iphase, GLOBAL_FACE, 1 ) = 0.0
                                if ( iv_incomming_flow ) cty_face_side( iv_iphase, GLOBAL_FACE, 1 ) = 1.0
                            else
                                iv_incomming_flow = cty_face_side( iv_iphase, GLOBAL_FACE, 1 ) > 0.5
                            end if
                        end if
                        if (not_OLD_VEL) then
                            DO iv_u_kloc = 1, Mdims%u_nloc
                              ! IF (.false.) THEN !<= this one for strong boundary conditions
                                IF (iv_incomming_flow) THEN ! Incomming...
                                    UGI_COEF_ELE_ALL(:, iv_iphase, iv_u_kloc)=iv_SUF_SIG_DIAGTEN_BC_GI
                                ELSE
                                    UGI_COEF_ELE_ALL(:, iv_iphase, iv_u_kloc)=1.0
                                ENDIF
                                UGI_COEF_ELE_ALL(:, iv_iphase, iv_u_kloc)= I_inv_adv_coef (iv_iphase) * matmul(perm%val(:,:,ele),UGI_COEF_ELE_ALL(:, iv_iphase, iv_u_kloc))
                            END DO
                        end if
                        if(iv_incomming_flow) UDGI_ALL(:, iv_iphase) = UDGI_ALL(:, iv_iphase) * iv_SUF_SIG_DIAGTEN_BC_GI
                  end do
                ELSE ! Specified vel bc.
                  !Majority of the times the BCs have zero velocity, check that before doing anything to save time
                  zero_vel_BC = maxval( abs(SUF_U_BC_ALL(:, :, &
                      1 + Mdims%u_snloc*(SELE-1) : Mdims%u_snloc*(SELE-1) + Mdims%u_snloc) ))<1e-30
                  UDGI_ALL = 0.0; UDGI_ALL_FOR_INV = 0.0; UGI_COEF_ELE_ALL = 0.0
                  DO iv_iphase = 1,final_phase
                      if (.not.zero_vel_BC) then
                        DO iv_u_skloc = 1, Mdims%u_snloc
                            iv_u_kloc = U_SLOC2LOC( iv_u_skloc )
                            IF(WIC_U_BC_ALL( 1, iv_iphase, SELE ) == 10) THEN
                                UDGI_ALL(:, iv_iphase) = UDGI_ALL(:, iv_iphase) + CV_funs%sufen( iv_u_kloc, GI ) * 0.5 * &
                                    SUF_U_BC_ALL(:, iv_iphase, Mdims%u_snloc* (SELE-1) +iv_u_skloc)
                                UDGI_ALL_FOR_INV(:, iv_iphase) = UDGI_ALL_FOR_INV(:, iv_iphase) + CV_funs%sufen( iv_u_kloc, GI ) * 0.5 * &
                                    SLOC_NU(:, iv_iphase, iv_u_skloc)
                                UGI_COEF_ELE_ALL(:, iv_iphase, iv_u_kloc)=0.5*ROW_SUM_INV_VI(:,iv_iphase)
                            ELSE
                                UDGI_ALL(:, iv_iphase) = UDGI_ALL(:, iv_iphase) + CV_funs%sufen( iv_u_kloc, GI )*SUF_U_BC_ALL(:, iv_iphase, Mdims%u_snloc* (SELE-1) +iv_u_skloc)
                            END IF

                        END DO
                        UDGI_ALL(:, iv_iphase) = UDGI_ALL(:, iv_iphase)  + I_inv_adv_coef (iv_iphase) * matmul(perm%val(:,:,ele),UDGI_ALL_FOR_INV(:, iv_iphase))
                      end if
                  END DO ! PHASE LOOP
                END IF
            ELSE IF( .not. between_elements) THEN!Only for same element/Continuous formulation !old flag: DISTCONTINUOUS_METHOD
                !vel(GI) = (vel * shape_functions)/sigma
                if (is_P0DGP1) then
                    forall (iv_iphase = 1:final_phase, iv_idim = 1:Mdims%ndim)
                        UDGI_ALL(iv_idim, iv_iphase) = I_inv_adv_coef(iv_iphase)*LOC_NU( iv_idim, iv_iphase, 1 )
                        UDGI2_ALL(iv_idim, iv_iphase) = J_inv_adv_coef(iv_iphase)*LOC_NU( iv_idim, iv_iphase, 1 )
                    end forall
                else
                    do iv_iphase = 1,final_phase
                        UDGI_ALL(:, iv_iphase) = I_inv_adv_coef(iv_iphase)*&
                            matmul(LOC_NU( :, iv_iphase, : ), CV_funs%sufen( :, GI ))
                        UDGI2_ALL(:, iv_iphase) = J_inv_adv_coef(iv_iphase)*&
                            matmul(LOC_NU( :, iv_iphase, : ), CV_funs%sufen( :, GI ))
                    end do
                end if
                !Get the projected velocity
                NDOTQ = 0.
                forall (iv_iphase = 1:final_phase, iv_idim = 1:Mdims%ndim)
                    NDOTQ(iv_iphase) = NDOTQ(iv_iphase) + CVNORMX_ALL(iv_idim, GI)* UDGI_ALL(iv_idim, iv_iphase)
                end forall
                ! NDOTQ  = MATMUL( CVNORMX_ALL(:, GI), UDGI_ALL )
                !Get the direction of the flow
                WHERE (NDOTQ < 0.0)
                    INCOME=1.0
                ELSE WHERE
                    INCOME=0.0
                END WHERE
                !Calculate velocity on the interface, either using upwinding or high order methods
                if (use_porous_limiter) then!high order
                    !Check if there is any point on using the limiter
                  if (maxval(abs(LOC_T_I - LOC_T_J)/VTOLFUN(LOC_T_I)) > RM8) then
                    !Calculate saturation at GI, necessary for the limiter
                    FEMTGI_IPHA = matmul(LOC_FEMT, CV_funs%scvfen(:,GI) )
                    ! ************NEW LIMITER**************************
                     !Call the limiter to obtain the limited saturation value at the interface
                    CALL ONVDLIM_ANO_MANY( final_phase, LIMT3, FEMTGI_IPHA, INCOME, &
                        LOC_T_I, LOC_T_J,int_XI_LIMIT, TUPWIND_IN, TUPWIND_OUT, &
                        DENOIN_B, CTILIN_B, DENOOU_B, CTILOU_B, FTILIN_B, FTILOU_B)
                    abs_tilde  = 0.5*(I_adv_coef  + ( LIMT3  - LOC_T_I  ) * I_adv_coef_grad +&
                        J_adv_coef  + ( LIMT3 - LOC_T_J  ) * J_adv_coef_grad  )

                    !Make sure the value of sigma is between bounds
                    abs_tilde = min(max(I_adv_coef,  J_adv_coef), &
                        max(min(I_adv_coef,  J_adv_coef),  abs_tilde ))
                  else !Just harmonic average
                    abs_tilde = 0.5*(I_adv_coef + J_adv_coef)
                  end if
                    !We need the projected velocity from the other node
                    ! NDOTQ2 = MATMUL( CVNORMX_ALL(:, GI), UDGI2_ALL )
                    NDOTQ2 = 0.
                    forall (iv_iphase = 1:final_phase, iv_idim = 1:Mdims%ndim)
                        NDOTQ2(iv_iphase) = NDOTQ2(iv_iphase) + CVNORMX_ALL(iv_idim, GI) * UDGI2_ALL(iv_idim, iv_iphase)
                    end forall
                    !Calculation of the velocity at the interface using the sigma at the interface
                    NDOTQ_TILDE = 0.5*( NDOTQ*I_adv_coef + NDOTQ2*J_adv_coef ) /abs_tilde
                    !Calculate the contribution of each side
                    INCOME = MIN(1.0, MAX(0.0, (NDOTQ_TILDE - NDOTQ)/VTOLFUN( NDOTQ2 - NDOTQ ) ))
                end if
                if ( cfs_here ) then
                    if ( cfs_store ) then
                        cty_face_side( 1:final_phase, GLOBAL_FACE, 1 ) = INCOME( 1:final_phase )
                    else
                        INCOME( 1:final_phase ) = cty_face_side( 1:final_phase, GLOBAL_FACE, 1 )
                    end if
                end if
                !Finally we calculate the velocity at the interface (still excluding permeability)
                DO iv_iphase = 1,final_phase
                    !Calculate contributions from each side
                    UDGI_ALL(:, iv_iphase) = UDGI_ALL(:, iv_iphase) * (1.0-INCOME(iv_iphase)) + UDGI2_ALL(:, iv_iphase) * INCOME(iv_iphase)
                END DO ! PHASE LOOP
                !Now apply the permeability to obtain finally UDGI_ALL
                if (permeability_jump) then
                  inv_harmonic_perm = 2.0*inverse((upwnd%inv_permeability(:,:,ele) + upwnd%inv_permeability(:,:,ele2)))
                    if (has_anisotropic_permeability) then
                        DO iv_iphase = 1,final_phase
                            !We use the harmonic average of the permeability
                            UDGI_ALL(:, iv_iphase) = matmul(UDGI_ALL(:, iv_iphase), inv_harmonic_perm)
                        end do
                    else !Avoid tensor multiplication if possible
                        forall (iv_iphase = 1:final_phase, iv_idim = 1:Mdims%ndim)
                            UDGI_ALL(iv_idim, iv_iphase) = UDGI_ALL(iv_idim, iv_iphase) * inv_harmonic_perm(iv_idim,iv_idim)
                        end forall
                    end if
                else
                    if (has_anisotropic_permeability) then
                        DO iv_iphase = 1,final_phase
                            UDGI_ALL(:, iv_iphase) = matmul(UDGI_ALL(:, iv_iphase), perm%val(:,:,ele))
                        end do
                    else !Avoid tensor multiplication if possible
                        forall (iv_iphase = 1:final_phase, iv_idim = 1:Mdims%ndim)
                            UDGI_ALL(iv_idim, iv_iphase) = UDGI_ALL(iv_idim, iv_iphase) * perm%val(iv_idim,iv_idim,ele)
                        end forall
                    end if
                end if
                if (not_OLD_VEL) then
                    if (has_anisotropic_permeability) then
                        do iv_idim = 1, Mdims%ndim
                            auxR = SUM(perm%val(iv_idim,:,ele))
                            RSUM = auxR
                            do iv_iphase = 1, final_phase
                                ROW_SUM_INV_VI(iv_idim,iv_iphase)=I_inv_adv_coef(iv_iphase) * auxR
                                ROW_SUM_INV_VJ(iv_idim,iv_iphase)=J_inv_adv_coef(iv_iphase) * RSUM
                            end do
                        end do
                    else
                        forall (iv_iphase = 1:final_phase, iv_idim = 1:Mdims%ndim)
                            ROW_SUM_INV_VI(iv_idim,iv_iphase)=I_inv_adv_coef(iv_iphase) * perm%val(iv_idim,iv_idim,ele)
                            ROW_SUM_INV_VJ(iv_idim,iv_iphase)=J_inv_adv_coef(iv_iphase) * perm%val(iv_idim,iv_idim,ele)
                        end forall
                    end if
                    if (is_P0DGP1) then
                        forall (iv_iphase = 1:final_phase, iv_idim = 1:Mdims%ndim)
                            UGI_COEF_ELE_ALL(iv_idim, iv_iphase, 1)=ROW_SUM_INV_VI(iv_idim,iv_iphase)* (1.0-INCOME(iv_iphase)) &
                                + ROW_SUM_INV_VJ(iv_idim,iv_iphase)* INCOME(iv_iphase)
                        end forall
                    else
                        DO iv_iphase = 1,final_phase
                            UGI_COEF_ELE_ALL(:, iv_iphase, :)=SPREAD(ROW_SUM_INV_VI(:,iv_iphase)* (1.0-INCOME(iv_iphase)) &
                                +ROW_SUM_INV_VJ(:,iv_iphase)* INCOME(iv_iphase), DIM=2, NCOPIES=Mdims%u_nloc)
                        END DO
                    end if
                end if
            ELSE !For discontinuous formulation (between elements but also can be used within). Does not use a TVD limiter but a weighting method
                !vel(GI) = (vel * shape_functions)/sigma
                do iv_iphase = 1,final_phase
                    !Velocity including sigma
                    UDGI_ALL(:, iv_iphase) = matmul(LOC_NU( :, iv_iphase, : ), CV_funs%sufen( :, GI ))
                    !Normal flow including sigma, to know direction of flow
                    NDOTQ(iv_iphase)  = dot_product( CVNORMX_ALL(:, GI),UDGI_ALL(:, iv_iphase))
                    !Actual advection velocity by removing the contribution of sigma (still not normalised by permeability)
                    UDGI_ALL(:, iv_iphase) = I_inv_adv_coef(iv_iphase) * UDGI_ALL(:, iv_iphase)
                end do
                do iv_iphase = 1,final_phase
                    !Velocity including sigma
                    UDGI2_ALL(:, iv_iphase) = matmul(LOC2_NU( :, iv_iphase, : ), CV_funs%sufen( :, GI ))
                    !Normal flow including sigma, to know direction of flow
                    NDOTQ2(iv_iphase) = dot_product( CVNORMX_ALL(:, GI),UDGI2_ALL(:, iv_iphase))
                    !Actual advection velocity by removing the contribution of sigma (still not normalised by permeability)
                    UDGI2_ALL(:, iv_iphase) = J_inv_adv_coef(iv_iphase)*UDGI2_ALL(:, iv_iphase)
                end do

                !Sigma averaged with the mass to be used as divisor
                iv_sigma_aver = 1./(I_adv_coef*MASS_CV_I+J_adv_coef*MASS_CV_J)
                do iv_iphase = 1,final_phase
                  !Calculate the contribution of each side, considering sigma and the volume of the CVs
                  if ( ( NDOTQ(iv_iphase) + NDOTQ2(iv_iphase) ) > 0.0 ) then
                    !We redefine sigma so that it detects oscillations using first order taylor series
                    iv_aux_tensor(iv_iphase) =  I_adv_coef(iv_iphase) + 0.5 * (LOC_T_J(iv_iphase) - LOC_T_I(iv_iphase)) * I_adv_coef_grad(iv_iphase)
                    !We limit the value
                    iv_aux_tensor(iv_iphase) = min(1000.*max(I_adv_coef(iv_iphase),  J_adv_coef(iv_iphase)), &
                    max(0.001*min(I_adv_coef(iv_iphase),  J_adv_coef(iv_iphase)), iv_aux_tensor(iv_iphase) ))
                    iv_aux_tensor(iv_iphase)= min( 1.0, I_inv_adv_coef(iv_iphase)* iv_aux_tensor(iv_iphase))
                    !Calculate importance of each side
                    iv_aux_tensor2(iv_iphase) = iv_aux_tensor(iv_iphase) * iv_sigma_aver(iv_iphase)* I_adv_coef(iv_iphase)*MASS_CV_I
                    !iv_aux_tensor2 has to be calculated before since iv_aux_tensor is rewritten!
                    iv_aux_tensor(iv_iphase) = (1.-iv_aux_tensor(iv_iphase)) + iv_aux_tensor(iv_iphase) * iv_sigma_aver(iv_iphase) * J_adv_coef(iv_iphase)*MASS_CV_J
                  else
                    !We redefine sigma so that it detects oscillations using first order taylor series
                    iv_aux_tensor(iv_iphase) =  J_adv_coef(iv_iphase) + 0.5 * (LOC_T_I(iv_iphase) - LOC_T_J(iv_iphase)) * J_adv_coef_grad(iv_iphase)
                    !We limit the value
                    iv_aux_tensor(iv_iphase) = min(1000.*max(I_adv_coef(iv_iphase),  J_adv_coef(iv_iphase)), &
                    max(0.001*min(I_adv_coef(iv_iphase),  J_adv_coef(iv_iphase)), iv_aux_tensor(iv_iphase) ))
                    iv_aux_tensor(iv_iphase)= min( 1.0, J_inv_adv_coef(iv_iphase) * iv_aux_tensor(iv_iphase))
                    !Calculate importance of each side
                    iv_aux_tensor2(iv_iphase) = (1.-iv_aux_tensor(iv_iphase)) + iv_aux_tensor(iv_iphase) * iv_sigma_aver(iv_iphase) * I_adv_coef(iv_iphase)*MASS_CV_I
                    !iv_aux_tensor2 has to be calculated before since iv_aux_tensor is rewritten!
                    iv_aux_tensor(iv_iphase) = iv_aux_tensor(iv_iphase) * iv_sigma_aver(iv_iphase) * J_adv_coef(iv_iphase)*MASS_CV_J
                  end if
                  if ( cfs_here ) then
                    if ( cfs_store ) then
                      cty_face_side( iv_iphase, GLOBAL_FACE, 1 ) = iv_aux_tensor( iv_iphase )
                      cty_face_side( iv_iphase, GLOBAL_FACE, 2 ) = iv_aux_tensor2( iv_iphase )
                    else
                      iv_aux_tensor( iv_iphase ) = cty_face_side( iv_iphase, GLOBAL_FACE, 1 )
                      iv_aux_tensor2( iv_iphase ) = cty_face_side( iv_iphase, GLOBAL_FACE, 2 )
                    end if
                  end if
                  !Calculation of the velocity at the GI point
                  UDGI_ALL(:, iv_iphase) = iv_aux_tensor(iv_iphase) * UDGI_ALL(:, iv_iphase) + iv_aux_tensor2(iv_iphase) * UDGI2_ALL(:, iv_iphase)
                end do
                !Now apply the permeability to obtain finally UDGI_ALL
                if (permeability_jump) then
                  inv_harmonic_perm = 2.0*inverse((upwnd%inv_permeability(:,:,ele) + upwnd%inv_permeability(:,:,ele2)))
                  DO iv_iphase = 1,final_phase
                  !We use the harmonic average of the permeability. Because we have the inverse (and we want the inverse) this is simplified
                    UDGI_ALL(:, iv_iphase) = matmul(UDGI_ALL(:, iv_iphase), inv_harmonic_perm)
                  end do
                else
                  DO iv_iphase = 1,final_phase
                    UDGI_ALL(:, iv_iphase) = matmul(UDGI_ALL(:, iv_iphase), perm%val(:,:,ele))
                  end do
                end if
                !Calculation of the coefficients at the GI point
                if (not_OLD_VEL) then
                  do iv_idim = 1, Mdims%ndim
                    auxR = SUM(perm%val(iv_idim,:,ele))
                    RSUM = auxR
                    if (between_elements) RSUM = SUM(perm%val(iv_idim,:,ele2))
                    do iv_iphase = 1, final_phase
                      ROW_SUM_INV_VI(iv_idim,iv_iphase)=I_inv_adv_coef(iv_iphase) * auxR
                      ROW_SUM_INV_VJ(iv_idim,iv_iphase)=J_inv_adv_coef(iv_iphase) * RSUM
                    end do
                  end do
                  IF( between_elements ) then
                    DO iv_iphase = 1,final_phase
                      UGI_COEF_ELE_ALL(:, iv_iphase, :) = iv_aux_tensor(iv_iphase)* SPREAD(ROW_SUM_INV_VI(:,iv_iphase), DIM=2, NCOPIES=Mdims%u_nloc)
                      UGI_COEF_ELE2_ALL(:, iv_iphase, :) = iv_aux_tensor2(iv_iphase) *SPREAD(ROW_SUM_INV_VJ(:,iv_iphase), DIM=2, NCOPIES=Mdims%u_nloc)
                    END DO
                  else !same element
                    DO iv_iphase = 1,final_phase
                      UGI_COEF_ELE_ALL(:, iv_iphase, :) = iv_aux_tensor(iv_iphase) * SPREAD(ROW_SUM_INV_VI(:,iv_iphase), DIM=2, NCOPIES=Mdims%u_nloc) +&
                      iv_aux_tensor2(iv_iphase) * SPREAD(ROW_SUM_INV_VJ(:,iv_iphase), DIM=2, NCOPIES=Mdims%u_nloc)
                    END DO
                  end if
              end if
            END IF Conditional_SELE

            ! ! Define whether flux is incoming or outgoing, depending on direction of flow
            NDOTQ = 0.
            forall (iv_iphase = 1:final_phase, iv_idim = 1:Mdims%ndim)
                NDOTQ(iv_iphase) = NDOTQ(iv_iphase) + CVNORMX_ALL(iv_idim, GI)* UDGI_ALL(iv_idim, iv_iphase)
            end forall
            WHERE ( NDOTQ >= 0. )
                INCOME = 0.
            ELSE WHERE
                INCOME = 1.
            END WHERE
            ! Calculate NDOTQNEW from NDOTQ
            if (not_OLD_VEL) then
                if (is_P0DGP1) then
                  NDOTQNEW = NDOTQ
                  forall (iv_iphase = 1:final_phase, iv_idim = 1:Mdims%ndim)
                      NDOTQNEW(iv_iphase) = NDOTQNEW(iv_iphase) + CVNORMX_ALL(iv_idim, GI)* UGI_COEF_ELE_ALL(iv_idim, iv_iphase,1)*&
                          ( LOC_U(iv_idim, iv_iphase,1)-LOC_NU(iv_idim, iv_iphase,1))
                  end forall
                    ! NDOTQNEW = NDOTQ + matmul(CVNORMX_ALL(:, GI), UGI_COEF_ELE_ALL(:, :,1)*&
                    !     ( LOC_U(:,:,1)-LOC_NU(:,:,1)))
                else
                    do iv_iphase = 1,final_phase
                        NDOTQNEW(iv_iphase) = NDOTQ(iv_iphase) + dot_product(matmul( CVNORMX_ALL(:, GI), UGI_COEF_ELE_ALL(:, iv_iphase,:)*&
                            ( LOC_U(:,iv_iphase,:)-LOC_NU(:,iv_iphase,:))), CV_funs%sufen( :, GI ))
                    end do
                end if
                IF( between_elements) THEN
                    ! We have a discontinuity between elements so integrate along the face...
                    DO iv_u_skloc = 1, Mdims%u_snloc
                        iv_u_kloc = U_SLOC2LOC(iv_u_skloc)
                        iv_u_kloc2 = U_OTHER_LOC( iv_u_kloc )
                        DO iv_idim = 1, Mdims%ndim
                            NDOTQNEW=NDOTQNEW + CV_funs%sufen( iv_u_kloc, GI ) * UGI_COEF_ELE2_ALL(iv_idim, :,iv_u_kloc2) &
                                * ( LOC2_U(iv_idim,:, iv_u_kloc ) - LOC2_NU(iv_idim,:,iv_u_kloc ) ) * CVNORMX_ALL(iv_idim, GI)
                        END DO
                    END DO
                END IF
            end if
            RETURN
        END SUBROUTINE GET_INT_VEL_POROUS_VEL

        subroutine FACE_THETA_MANY(  FTHETA, INTERFACE_TRACK, T_NODJ_IPHA, T_NODI_IPHA, TOLD_NODJ_IPHA, TOLD_NODI_IPHA )
            IMPLICIT NONE
            ! Define face value of theta
            REAL, DIMENSION( final_phase ), intent(in) :: T_NODJ_IPHA, T_NODI_IPHA,  &
                TOLD_NODJ_IPHA, TOLD_NODI_IPHA
            real, dimension(final_phase) :: FTHETA
            LOGICAL, intent(in) :: INTERFACE_TRACK
            ! Local variables

            INTEGER :: IPHASE

            IF( CV_THETA >= 0.0) THEN ! Specified
                FTHETA = CV_THETA
            ELSE ! Non-linear
                HF    = NDOTQ * LIMDT + DIFF_COEF_DIVDX * ( T_NODI_IPHA - T_NODJ_IPHA )
                HFOLD = NDOTQOLD * LIMDTOLD + DIFF_COEFOLD_DIVDX * ( TOLD_NODI_IPHA - TOLD_NODJ_IPHA )
                GF = TOLFUN_MANY( DT *  (HF - HFOLD) )
                PINVTH = HDC * ( T_NODI_IPHA - TOLD_NODI_IPHA ) / GF
                QINVTH = HDC * ( T_NODJ_IPHA - TOLD_NODJ_IPHA ) / GF
                ! 0.5 is the original value.
                !       FTHETA = MAX( 0.5, 1. - 0.5 * MIN( ABS( PINVTH ), ABS( QINVTH )))
                !       FTHETA = MAX( 0.5, 1. - 0.25 * MIN( ABS( PINVTH ), ABS( QINVTH )))
                IF(INTERFACE_TRACK) THEN ! For interface tracking use forward Euler as much as possible...
                    !            FTHETA = MAX( 0.0, 1. - 0.125 * MIN( ABS( PINVTH ), ABS( QINVTH )))
                    DO IPHASE=1,final_phase
                        FTHETA(IPHASE) = MAX( 0.0, 1. - 0.5 * MIN( ABS( PINVTH(IPHASE) ), ABS( QINVTH(IPHASE) )))
                    END DO
                ELSE ! for Crank Nickolson time stepping base scheme...
                    DO IPHASE=1,final_phase!with no wells this is the same to final_phase
                        FTHETA(IPHASE) = MAX( 0.5, 1. - 0.125 * MIN( ABS( PINVTH(IPHASE) ), ABS( QINVTH(IPHASE) )))
                    END DO
                    ! if (final_phase /= final_phase) then!for wells we impose implicit euler, the Courant number is massive anyway...
                    !     FACE_THETA_MANY(final_phase + 1 : final_phase) = 1.0!<=backward euler
                    ! end if
                ENDIF
            ENDIF
            RETURN

        END subroutine FACE_THETA_MANY

        subroutine get_neigbouring_lists(JCOUNT_KLOC, ICOUNT_KLOC, JCOUNT_KLOC2 ,ICOUNT_KLOC2,&
                                        C_JCOUNT_KLOC, C_ICOUNT_KLOC, C_JCOUNT_KLOC2, C_ICOUNT_KLOC2 )
        implicit none
            integer, dimension(:), intent(inout):: JCOUNT_KLOC, ICOUNT_KLOC, JCOUNT_KLOC2 ,ICOUNT_KLOC2
            integer, dimension(:), intent(inout):: C_JCOUNT_KLOC, C_ICOUNT_KLOC, C_JCOUNT_KLOC2, C_ICOUNT_KLOC2
            !Local variables
            integer :: U_KLOC, U_NODK, JCOUNT, COUNT, ICOUNT
          ! could retrieve JCOUNT_KLOC and ICOUNT_KLOC from storage depending on quadrature point GLOBAL_FACE
            DO U_KLOC = 1, Mdims%u_nloc
                U_NODK = ndgln%u( ( ELE - 1 ) * Mdims%u_nloc + U_KLOC )
                JCOUNT = 0
                DO COUNT = Mspars%CT%fin( CV_NODI ), Mspars%CT%fin( CV_NODI + 1 ) - 1
                    IF ( Mspars%CT%col( COUNT ) == U_NODK ) THEN
                        JCOUNT = COUNT
                        EXIT
                    END IF
                END DO
                JCOUNT_KLOC( U_KLOC ) = JCOUNT
                if(integrate_other_side) then
                    ! for integrating just on one side...
                    ICOUNT = 0
                    DO COUNT = Mspars%CT%fin( CV_NODJ ), Mspars%CT%fin( CV_NODJ + 1 ) - 1
                        IF ( Mspars%CT%col( COUNT ) == U_NODK ) THEN
                            ICOUNT = COUNT
                            EXIT
                        END IF
                    END DO
                    ICOUNT_KLOC( U_KLOC ) = ICOUNT
                endif
            END DO
            IF ( between_elements ) THEN
                DO U_KLOC =  1, Mdims%u_nloc
                    U_NODK = ndgln%u( ( ELE2 - 1 ) * Mdims%u_nloc + U_KLOC )
                    JCOUNT = 0
                    DO COUNT = Mspars%CT%fin( CV_NODI ), Mspars%CT%fin( CV_NODI + 1 ) - 1
                        IF ( Mspars%CT%col( COUNT ) == U_NODK ) THEN
                            JCOUNT = COUNT
                            EXIT
                        END IF
                    END DO
                    JCOUNT_KLOC2( U_KLOC ) = JCOUNT
                    if(integrate_other_side) then
                        ! for integrating just on one side...
                        ICOUNT = 0
                        DO COUNT = Mspars%CT%fin( CV_NODJ ), Mspars%CT%fin( CV_NODJ + 1 ) - 1
                            IF ( Mspars%CT%col( COUNT ) == U_NODK ) THEN
                                ICOUNT = COUNT
                                EXIT
                            END IF
                        END DO
                        ICOUNT_KLOC2( U_KLOC ) = ICOUNT
                    endif
                END DO
            END IF ! endof IF ( between_elements ) THEN
            IF(GET_C_IN_CV_ADVDIF_AND_CALC_C_CV) THEN
                ! could retrieve JCOUNT_KLOC and ICOUNT_KLOC from storage depending on quadrature point GLOBAL_FACE
                DO U_KLOC = 1, Mdims%u_nloc
                    U_NODK = ndgln%u( ( ELE - 1 ) * Mdims%u_nloc + U_KLOC )
                    JCOUNT = 0
                    DO COUNT = Mspars%C%fin( U_NODK ), Mspars%C%fin( U_NODK + 1 ) - 1
                        IF ( Mspars%C%col( COUNT ) == CV_NODI ) THEN
                            JCOUNT = COUNT
                            EXIT
                        END IF
                    END DO
                    C_JCOUNT_KLOC( U_KLOC ) = JCOUNT
                    if(integrate_other_side) then
                        ! for integrating just on one side...
                        ICOUNT = 0
                        DO COUNT = Mspars%C%fin( U_NODK ), Mspars%C%fin( U_NODK + 1 ) - 1
                            IF ( Mspars%C%col( COUNT ) == CV_NODJ ) THEN
                                ICOUNT = COUNT
                                EXIT
                            END IF
                        END DO
                        C_ICOUNT_KLOC( U_KLOC ) = ICOUNT
                    endif
                END DO
                IF ( between_elements ) THEN
                    DO U_KLOC =  1, Mdims%u_nloc
                        U_NODK = ndgln%u( ( ELE2 - 1 ) * Mdims%u_nloc + U_KLOC )
                        JCOUNT = 0
                        DO COUNT = Mspars%C%fin( U_NODK ), Mspars%C%fin( U_NODK + 1 ) - 1
                            IF ( Mspars%C%col( COUNT ) == CV_NODI ) THEN
                                JCOUNT = COUNT
                                EXIT
                            END IF
                        END DO
                        C_JCOUNT_KLOC2( U_KLOC ) = JCOUNT
                        if(integrate_other_side) then
                            ! for integrating just on one side...
                            ICOUNT = 0
                            DO COUNT = Mspars%C%fin( U_NODK ), Mspars%C%fin( U_NODK + 1 ) - 1
                                IF ( Mspars%C%col( COUNT ) == CV_NODJ ) THEN
                                    ICOUNT = COUNT
                                    EXIT
                                END IF
                            END DO
                            C_ICOUNT_KLOC2( U_KLOC ) = ICOUNT
                        endif
                    END DO
                END IF ! endof IF ( between_elements ) THEN
            ENDIF ! ENDOF IF(GET_C_IN_CV_ADVDIF_AND_CALC_C_CV) THEN
        end subroutine get_neigbouring_lists

        subroutine mass_conservation_check_and_outfluxes(calculate_mass_delta, outfluxes, DEN_ALL, flag)
            ! Subroutine to calculate the integrated flux across a boundary with the specified surface_ids given that the massflux has been already stored elsewhere
            !also used to calculate mass conservation

            !The check is done as follows:
            !First the mass at the beginning of the time-level is calculated in the reservoir
            !Second the input and output throughtout all the boundaries is calculated
            !Third the mass at the current saturation fixed point iteration is calculated within the domain
            !Finally, due to mass conservation and given a constant total volume of the domain the mass check is done as follows:
            ! Mass_error = abs (Mass_present_resv - Mass_initial_resv + Difference_Mass_io )/Maximum_flux
            ! in this way the mass error is normalise based on the mass flux.
            implicit none
            integer, intent(in) :: flag
            type (multi_outfluxes), intent(inout) :: outfluxes
            real, dimension(:,:), intent(inout) :: calculate_mass_delta
            REAL, DIMENSION( :, : ), intent( in) :: DEN_ALL!Density including the boussinesq aprox.
            !Local variables
            integer :: iphase, k
            real :: tmp1, tmp2, tmp3, maxflux
            type(vector_field), pointer :: Por
            ! After looping over all elements, calculate the mass change inside the domain normalised to the mass inside the domain at t=t-1
            ! Difference in Total mass

            select case (flag)
                case (1)
                    !Initialise values
                    if (first_nonlinear_time_step ) then
                        calculate_mass_delta(:,1) = 0.0 ! reinitialise
                        call calculate_internal_volume( packed_state, Mdims, Mass_ELE, &
                            calculate_mass_delta(1:Mdims%n_in_pres,1) , ndgln%cv, DEN_ALL)
                        !DISABLED AS IT DOES NOT WORK WELL AND IT DOES ACCOUNT FOR A VERY TINY FRACTION OF THE OVERALL MASS
                       ! if (Mdims%npres >1)then!consider as well the pipes
                       !     call calculate_internal_volume( packed_state, Mdims, pipes_aux%MASS_PIPE, &
                       !         calculate_mass_delta(:,1) , ndgln%cv, eles_with_pipe)
                       ! end if
                    endif
                    if (outfluxes%calculate_flux) then
                        ! Extract the Porosity
                        Por => extract_vector_field( packed_state, "Porosity" )

                        ! Calculate Pore volume
                        outfluxes%porevolume = 0.0
                        DO ELE = 1, Mdims%totele
                            if (element_owned(tracer, ele)) then
                                outfluxes%porevolume = outfluxes%porevolume + MASS_ELE(ELE) * Por%val(1,ELE)
                            end if
                        END DO

                        call allsum(outfluxes%porevolume) ! Now sum the value over all processors

                    end if
                case default!Now calculate mass conservation
                    !Calculate internal masses of each phase
                    calculate_mass_internal = 0.
                    call calculate_internal_volume( packed_state, Mdims, Mass_ELE, &
                        calculate_mass_internal(1:Mdims%n_in_pres) , ndgln%cv, DEN_ALL)
                   !DISABLED AS IT DOES NOT WORK WELL AND IT DOES ACCOUNT FOR A VERY TINY FRACTION OF THE OVERALL MASS
                   ! if (Mdims%npres >1) then!consider as well the pipes
                   !     call calculate_internal_volume( packed_state, Mdims, pipes_aux%MASS_PIPE, &
                   !         calculate_mass_internal(:) , ndgln%cv, eles_with_pipe)
                   ! end if

                    tmp1 = sum(calculate_mass_internal)!<=mass inside the domain
                    tmp2 = sum(calculate_mass_delta(:,1))!<= mass inside the domain at the beginning of the time-level
                    tmp3 = sum(bcs_outfluxes(:, :, 0))*dt!<= mass phase i across all the boundaries
                    if (isparallel()) then
                        call allsum(tmp1)
                        call allsum(tmp2)
                        call allsum(tmp3)
                    end if
                    !Obtain the maximum flux and use this to normalise
                    maxflux = 0.
                    do iphase = 1, Mdims%nphase
                        maxflux= max(maxflux, abs(sum(bcs_outfluxes(iphase, :, 0)))*dt)
                    end do

                    !Calculate possible mass creation inside the code
                    if (tmp2 > 1d-8) then
                        calculate_mass_delta(1,2) = abs( tmp1 - tmp2 + tmp3 ) / tmp2 !We normise by the maximum flux
                    else
                        calculate_mass_delta(1,2) = 0.
                    end if

                    !If calculate outfluxes then do it now
                    if (outfluxes%calculate_flux) then
                        !Retrieve only the values of bcs_outfluxes we are interested in
                        do k = 1, size(outfluxes%outlet_id)
                            do iphase = 1, Mdims%nphase
                                outfluxes%totout     (iphase, k) = sum(bcs_outfluxes     ( iphase, :, k))
                                outfluxes%totout_vol (iphase, k) = sum(bcs_outfluxes_vol ( iphase, :, k))
                                outfluxes%totout_mass(iphase, k) = sum(bcs_outfluxes_mass( iphase, :, k))
                            end do
                        end do
                        ! Having finished loop over elements etc. Pass the total flux across all boundaries to the global variable totout
                        if (isParallel()) then
                            do k = 1,size(outfluxes%outlet_id)
                                ! Ensure all processors have the correct value of totout for parallel runs
                                do iphase = 1, Mdims%nphase
                                    call allsum(outfluxes%totout     (iphase, k))
                                    call allsum(outfluxes%totout_vol (iphase, k))
                                    call allsum(outfluxes%totout_mass(iphase, k))
                                end do
                            end do
                        end if
                    end if
            end select


        end subroutine mass_conservation_check_and_outfluxes

    END SUBROUTINE CV_ASSEMB


    !> This sub calculates the limited face values TDADJ(1...SNGI) from the central
    !> difference face values TDCEN(1...SNGI) using a NVD shceme.
    !> INCOME(1...SNGI)=1 for incomming to element ELE  else =0.
    !> LIBETA is the flux limiting parameter.
    !> TDMAX(PELE)=maximum of the surrounding 6 element values of element PELE.
    !> TDMIN(PELE)=minimum of the surrounding 6 element values of element PELE.
    !> PELEOT=element at other side of current face.
    !> ELEOT2=element at other side of the element ELEOTH.
    !> ELESID=element next to oposing current face.
    !> DENOIN, CTILIN, DENOOU, CTILOU, FTILIN, FTILOU => memory
    !> The elements are arranged in this order: ELEOT2,ELE, PELEOT, ELESID.
    !> This sub finds the neighbouring elements. Suppose that this is the face IFACE.
    !>---------------------------------------------------
    !>|   ELEOT2   |   ELEOTH   |   ELE     |   ELESID   |
    !>---------------------------------------------------
    !> TAIN         THALF       TAOUT
    !>---------------------------------------------------
    !>TEXTIN
    !>TEXOUT
    !---------------------------------------------------
    PURE SUBROUTINE ONVDLIM_ANO_MANY( NFIELD, &
        TDLIM, TDCEN, INCOME, &
        ETDNEW_PELE, ETDNEW_PELEOT, XI_LIMIT,  &
        TUPWIN, TUPWI2, DENOIN, CTILIN, DENOOU, CTILOU, FTILIN, FTILOU )
        implicit none
        INTEGER, intent( in ) :: NFIELD
        REAL, DIMENSION( NFIELD ), intent( inout ) :: TDLIM
        REAL, DIMENSION( NFIELD ), intent( in ) :: TDCEN, INCOME, XI_LIMIT, TUPWIN, TUPWI2
        REAL, DIMENSION( NFIELD ), intent( in ) :: ETDNEW_PELE, ETDNEW_PELEOT
        real, dimension( NFIELD ), intent(inout) :: DENOIN, CTILIN, DENOOU, CTILOU, FTILIN, FTILOU
        ! Local variables
        REAL, PARAMETER :: TOLER=1.0E-10

        DENOIN = ( ETDNEW_PELE - TUPWIN )
        where( ABS( DENOIN ) < TOLER )
            DENOIN = SIGN( TOLER, DENOIN )
        end where
        CTILIN = ( ETDNEW_PELEOT - TUPWIN ) / DENOIN
        ! Calculate normalisation parameters for out going velocities
        DENOOU = ( ETDNEW_PELEOT - TUPWI2 )
        where( ABS( DENOOU ) < TOLER )
            DENOOU = SIGN( TOLER, DENOOU )
        end where
        CTILOU = ( ETDNEW_PELE - TUPWI2 ) / DENOOU
        FTILIN = ( TDCEN - TUPWIN ) / DENOIN
        FTILOU = ( TDCEN - TUPWI2 ) / DENOOU
        ! Velocity is going out of element
        TDLIM =        INCOME   * ( TUPWIN + NVDFUNNEW_MANY( FTILIN, CTILIN, XI_LIMIT ) * DENOIN ) &
            + ( 1.0 - INCOME ) * ( TUPWI2 + NVDFUNNEW_MANY( FTILOU, CTILOU, XI_LIMIT ) * DENOOU )
        TDLIM = MAX( TDLIM, 0.0 )
        RETURN
    END SUBROUTINE ONVDLIM_ANO_MANY

    !> Checks whether a field is constant or not. Although I think this check is terrible,
    !> no alternatives have provided the same functionality so far
    SUBROUTINE IS_FIELD_CONSTANT(IGOT_T_CONST, IGOT_T_CONST_VALUE, T_ALL, CV_NONODS)
        !SPRINT_TO_DO THIS SUBROUTINE IS HORRIBLE!!!! we need to find another way of checking if a field is constant!
        LOGICAL IGOT_T_CONST
        REAL IGOT_T_CONST_VALUE
        INTEGER CV_NONODS
        REAL T_ALL(CV_NONODS)
        real, parameter :: tolerance = 1.e-10, tolerance2 = 1.e-5
        ! Local variables...
        REAL RMAX,RMIN,PERCENT
        INTEGER I

        RMIN=+1.e+20
        RMAX=-1.e+20
        DO I=1,CV_NONODS
            RMAX=MAX(RMAX, T_ALL(I))
            RMIN=MIN(RMIN, T_ALL(I))
        END DO

        PERCENT = ABS(RMAX-RMIN)/MAX(ABS(RMIN),ABS(RMAX),tolerance)

        IGOT_T_CONST=PERCENT < tolerance2

        IGOT_T_CONST_VALUE = RMAX
        RETURN
    END SUBROUTINE IS_FIELD_CONSTANT




    !> @brief Copies memory into the same large array to then perform a projection from CV to FE
    SUBROUTINE PACK_LOC( LOC_F, T_ALL, NPHASE, IPT, IGOT_T_PACK )
        ! If PACK then pack T_ALL into LOC_F as long at IGOT_T==1 and STORE and not already in storage.
        IMPLICIT NONE
        INTEGER, intent( in ) :: NPHASE
        ! GLOBAL_FACE is the quadrature point which helps point into the storage memory
        INTEGER, intent( inout ) :: IPT
        LOGICAL, DIMENSION(:), intent( in ) :: IGOT_T_PACK
        REAL, DIMENSION(:), intent( in ) :: T_ALL
        REAL, DIMENSION(:), intent( inout ) :: LOC_F
        ! local variables...
        INTEGER :: IPHASE

        DO IPHASE=1,nphase
            IF(IGOT_T_PACK(IPHASE)) THEN ! Put into packing vector LOC_F
                LOC_F(IPT) = T_ALL(IPHASE)
                IPT=IPT+1
            ENDIF
        END DO

        RETURN
    END SUBROUTINE PACK_LOC

    !> If PACK then UNpack loc_f into T_ALL  as long at IGOT_T==1 and STORE and not already in storage.
    SUBROUTINE UNPACK_LOC( LOC_F, T_ALL, NPHASE, IPT, IGOT_T_PACK, IGOT_T_CONST, IGOT_T_CONST_VALUE)
        IMPLICIT NONE
        INTEGER, intent( in ) :: NPHASE
        !INTEGER, intent( in ) :: GLOBAL_FACE
        ! GLOBAL_FACE is the quadrature point which helps point into the storage memory
        INTEGER, intent( inout ) :: IPT
        LOGICAL, DIMENSION(NPHASE), intent( in ) :: IGOT_T_PACK, IGOT_T_CONST
        REAL, DIMENSION(NPHASE), intent( inout ) :: T_ALL
        REAL, DIMENSION(NPHASE), intent( in ) :: IGOT_T_CONST_VALUE
        REAL, DIMENSION(:), intent( in ) :: LOC_F
        ! local variables...
        INTEGER :: IPHASE


        DO IPHASE=1,nphase
            IF(IGOT_T_PACK(IPHASE)) THEN
                T_ALL(IPHASE) = LOC_F(IPT)
                IPT=IPT+1
                if (.not.IGOT_T_CONST(IPHASE)) then
                    !This option is not considered yet
                ENDIF
            ELSE IF(IGOT_T_CONST(IPHASE)) THEN
                T_ALL(IPHASE) = IGOT_T_CONST_VALUE(IPHASE)
            ELSE ! Set to 1 as last resort e.g. for T2, T2OLD
                T_ALL(IPHASE) = 1.0
            ENDIF
        END DO

        RETURN
    END SUBROUTINE UNPACK_LOC


    !> If PACK then pack T_ALL into LOC_F as long at IGOT_T==1 and STORE and not already in storage.
    SUBROUTINE PACK_OR_UNPACK_LOC( LOC_F, T_ALL, NPHASE, NFIELD, IPT, PACK, STORE, IGOT_T )
        LOGICAL, intent( in ) :: STORE, PACK
        INTEGER, intent( in ) :: NPHASE, IGOT_T, NFIELD
        !INTEGER, intent( in ) :: GLOBAL_FACE
        ! GLOBAL_FACE is the quadrature point which helps point into the storage memory
        INTEGER, intent( inout ) :: IPT
        REAL, DIMENSION(NPHASE), intent( inout ) :: T_ALL
        REAL, DIMENSION(NFIELD), intent( inout ) :: LOC_F
        ! local variables...
        LOGICAL :: IN_STORAGE

        IN_STORAGE = .FALSE.
        IF(STORE) THEN
            ! IF STORE then look to see if in storage
            IN_STORAGE = .FALSE.
        ENDIF

        IF(IGOT_T==1) THEN
            IF(PACK) THEN
                ! Pack solution into LOC_F
                IF(.NOT.IN_STORAGE) THEN
                    LOC_F(IPT:IPT-1+NPHASE) = T_ALL(:)
                    IPT=IPT+NPHASE
                ENDIF
            ELSE
                ! Unpack...
                IF(STORE) THEN
                    IF(.NOT.IN_STORAGE) THEN ! See if we are already storing limited value
                    ENDIF
                    ! Put LOC_F(1:NPHASE, CV_KLOC) = DEN_ALL( 1:NPHASE, CV_NODK ) into storage...
                    !                      T_ALL = LOC_F ???
                    IPT=IPT+NPHASE
                ELSE
                    ! Put LOC_F(1:NPHASE, CV_KLOC) = DEN_ALL( 1:NPHASE, CV_NODK ) into storage...
                    T_ALL(:) = LOC_F(IPT:IPT-1+NPHASE)
                    IPT=IPT+NPHASE
                ENDIF

            ENDIF ! ENDOF IF(PACK) THEN ELSE
        ENDIF ! END OF IF(IGOT_T==1) THEN
        RETURN
    END SUBROUTINE PACK_OR_UNPACK_LOC

    !> This subroutine is for fields that have already size final_phase - 1
    !> Checks if the fields are constant or not, stored in IGOT_T_PACK, based on that introduces the field into LOC_F
    !> to later on apply the limiters on all the fields at once
    SUBROUTINE PACK_LOC_ALL1( LOC_F, field1, oldfield1, field2, oldfield2, field3, oldfield3, IGOT_T_PACK, use_volume_frac_T2, nfield )
        !sprint_to_do Hopefully this reduces slicing
        IMPLICIT NONE
        LOGICAL, DIMENSION(:,:), intent( in ) :: IGOT_T_PACK
        REAL, DIMENSION(:), intent( in ) :: field1, oldfield1, field2, oldfield2, field3, oldfield3
        REAL, DIMENSION(:), intent( inout ) :: LOC_F
        logical, intent(in) :: use_volume_frac_T2
        integer, intent(in) :: nfield
        ! local variables...
        INTEGER :: ipt

        IPT=1;LOC_F = 0.!<= Extremely important to initialise LOC_F here
        CALL PACK_LOC( LOC_F, field1,    nfield, IPT, IGOT_T_PACK(:,1) )
        CALL PACK_LOC( LOC_F, oldfield1, nfield, IPT, IGOT_T_PACK(:,2) )
        CALL PACK_LOC( LOC_F, field2,    nfield, IPT, IGOT_T_PACK(:,3) )
        CALL PACK_LOC( LOC_F, oldfield2, nfield, IPT, IGOT_T_PACK(:,4) )
        IF(use_volume_frac_T2) THEN
          CALL PACK_LOC( LOC_F, field3,  nfield, IPT, IGOT_T_PACK(:,5) )
          CALL PACK_LOC( LOC_F,oldfield3,nfield, IPT, IGOT_T_PACK(:,6) )
        ENDIF

    END SUBROUTINE PACK_LOC_ALL1


    !>This subrotuine is for fields that are bigger than final_phase - start_phase
    !> Checks if the fields are constant or not, stored in IGOT_T_PACK, based on that introduces the field into LOC_F
    !> to later on apply the limiters on all the fields at once
    !sprint_to_do Hopefully this reduces slicing
    SUBROUTINE PACK_LOC_ALL2( LOC_F, field1, oldfield1, field2, oldfield2, field3, oldfield3,&
            IGOT_T_PACK, use_volume_frac_T2, start_phase, final_phase, nodi )
        !SPRINT_TO_DO THIS ONE IS NOW DEPRECATED!
        IMPLICIT NONE
        LOGICAL, DIMENSION(:,:), intent( in ) :: IGOT_T_PACK
        REAL, DIMENSION(:,:), intent( in ) :: field1, oldfield1, field2, oldfield2, field3, oldfield3
        REAL, DIMENSION(:), intent( inout ) :: LOC_F
        logical, intent(in) :: use_volume_frac_T2
        integer, intent(in) :: start_phase, final_phase, nodi
        ! local variables...
        INTEGER :: ipt, nfield
        nfield = final_phase - start_phase + 1

        IPT=1; LOC_F = 0.!<= Extremely important to initialise LOC_F here
        CALL PACK_LOC( LOC_F, field1(start_phase : final_phase, nodi),    nfield, IPT, IGOT_T_PACK(:,1) )
        CALL PACK_LOC( LOC_F, oldfield1(start_phase : final_phase, nodi), nfield, IPT, IGOT_T_PACK(:,2) )
        CALL PACK_LOC( LOC_F, field2(start_phase : final_phase, nodi),    nfield, IPT, IGOT_T_PACK(:,3) )
        CALL PACK_LOC( LOC_F, oldfield2(start_phase : final_phase, nodi), nfield, IPT, IGOT_T_PACK(:,4) )
        IF(use_volume_frac_T2) THEN
          CALL PACK_LOC( LOC_F, field3(start_phase : final_phase, nodi),  nfield, IPT, IGOT_T_PACK(:,5) )
          CALL PACK_LOC( LOC_F,oldfield3(start_phase : final_phase, nodi),nfield, IPT, IGOT_T_PACK(:,6) )
        ENDIF

    END SUBROUTINE PACK_LOC_ALL2

    !>This subrotuine is for fields that are bigger than final_phase - start_phase
    !> Checks if the fields are constant or not, stored in IGOT_T_PACK, based on that introduces the field into LOC_F
    !> to later on apply the limiters on all the fields at once. This one is for integer fields
    !sprint_to_do Hopefully this reduces slicing
    SUBROUTINE PACK_LOC_ALL3( LOC_F, field1, oldfield1, field2, oldfield2, field3, oldfield3,&
            IGOT_T_PACK, use_volume_frac_T2, start_phase, final_phase, nodi )
        !SPRINT_TO_DO THIS ONE IS NOW DEPRECATED!
        IMPLICIT NONE
        LOGICAL, DIMENSION(:,:), intent( in ) :: IGOT_T_PACK
        integer, DIMENSION(:,:), intent( in ) :: field1, oldfield1, field2, oldfield2, field3, oldfield3
        integer, DIMENSION(:), intent( inout ) :: LOC_F
        logical, intent(in) :: use_volume_frac_T2
        integer, intent(in) :: start_phase, final_phase, nodi
        ! local variables...
        INTEGER :: ipt, nfield
        nfield = final_phase - start_phase + 1

        IPT=1; LOC_F = 0.!<= Extremely important to initialise LOC_F here
        CALL I_PACK_LOC( LOC_F, field1(start_phase : final_phase, nodi),    nfield, IPT, IGOT_T_PACK(:,1) )
        CALL I_PACK_LOC( LOC_F, oldfield1(start_phase : final_phase, nodi), nfield, IPT, IGOT_T_PACK(:,2) )
        CALL I_PACK_LOC( LOC_F, field2(start_phase : final_phase, nodi),    nfield, IPT, IGOT_T_PACK(:,3) )
        CALL I_PACK_LOC( LOC_F, oldfield2(start_phase : final_phase, nodi), nfield, IPT, IGOT_T_PACK(:,4) )
        IF(use_volume_frac_T2) THEN
          CALL I_PACK_LOC( LOC_F, field3(start_phase : final_phase, nodi),  nfield, IPT, IGOT_T_PACK(:,5) )
          CALL I_PACK_LOC( LOC_F,oldfield3(start_phase : final_phase, nodi),nfield, IPT, IGOT_T_PACK(:,6) )
        ENDIF

      contains
      !> If PACK then pack T_ALL into LOC_F as long at IGOT_T==1 and STORE and not already in storage.
        SUBROUTINE I_PACK_LOC( LOC_F, T_ALL, NPHASE, IPT, IGOT_T_PACK )
            IMPLICIT NONE
            INTEGER, intent( in ) :: NPHASE
            ! GLOBAL_FACE is the quadrature point which helps point into the storage memory
            INTEGER, intent( inout ) :: IPT
            LOGICAL, DIMENSION(NPHASE), intent( in ) :: IGOT_T_PACK
            INTEGER, DIMENSION(NPHASE), intent( in ) :: T_ALL
            INTEGER, DIMENSION(:), intent( inout ) :: LOC_F
            ! local variables...
            INTEGER :: IPHASE

            DO IPHASE=1,nphase
                IF(IGOT_T_PACK(IPHASE)) THEN ! Put into packing vector LOC_F
                    LOC_F(IPT) = T_ALL(IPHASE)
                    IPT=IPT+1
                ENDIF
            END DO

            RETURN
        END SUBROUTINE I_PACK_LOC
    END SUBROUTINE PACK_LOC_ALL3

    !> If PACK then pack T_ALL into LOC_F as long at IGOT_T==1 and STORE and not already in storage.
    SUBROUTINE I_PACK_LOC( LOC_F, T_ALL, NPHASE, IPT, IGOT_T_PACK )
        IMPLICIT NONE
        INTEGER, intent( in ) :: NPHASE
        ! GLOBAL_FACE is the quadrature point which helps point into the storage memory
        INTEGER, intent( inout ) :: IPT
        LOGICAL, DIMENSION(NPHASE), intent( in ) :: IGOT_T_PACK
        INTEGER, DIMENSION(NPHASE), intent( in ) :: T_ALL
        INTEGER, DIMENSION(:), intent( inout ) :: LOC_F
        ! local variables...
        INTEGER :: IPHASE

        DO IPHASE=1,nphase
            IF(IGOT_T_PACK(IPHASE)) THEN ! Put into packing vector LOC_F
                LOC_F(IPT) = T_ALL(IPHASE)
                IPT=IPT+1
            ENDIF
        END DO

        RETURN
    END SUBROUTINE I_PACK_LOC

    !> If PACK then UNpack loc_f into T_ALL  as long at IGOT_T==1 and STORE and not already in storage.
    !> Checks if the fields are constant or not, stored in IGOT_T_PACK, based on that introduces the LOC_F into the field
    !> or use a constant value. This is after the limiters have been applied
    !This should reduce slicing!
    SUBROUTINE UNPACK_LOC_ALL( LOC_F, field1, oldfield1, field2, oldfield2, field3, oldfield3,&
                              IGOT_T_PACK, IGOT_T_CONST, IGOT_T_CONST_VALUE, use_volume_frac_T2, nfield)
        IMPLICIT NONE
        LOGICAL, DIMENSION(:,:), intent( in ) :: IGOT_T_PACK, IGOT_T_CONST
        REAL, DIMENSION(:), intent( inout ) :: field1, oldfield1, field2, oldfield2, field3, oldfield3
        REAL, DIMENSION(:,:), intent( in ) :: IGOT_T_CONST_VALUE
        REAL, DIMENSION(:), intent( in ) :: LOC_F
        logical, intent(in) :: use_volume_frac_t2
        integer, intent(in) :: nfield

        ! local variables...
        INTEGER :: ipt

        IPT=1
        CALL UNPACK_LOC( LOC_F, field1,    nfield, IPT, IGOT_T_PACK(:,1), IGOT_T_CONST(:,1), IGOT_T_CONST_VALUE(:,1))
        CALL UNPACK_LOC( LOC_F, oldfield1, nfield, IPT, IGOT_T_PACK(:,2), IGOT_T_CONST(:,2), IGOT_T_CONST_VALUE(:,2))
        CALL UNPACK_LOC( LOC_F, field2,    nfield, IPT, IGOT_T_PACK(:,3), IGOT_T_CONST(:,3), IGOT_T_CONST_VALUE(:,3))
        CALL UNPACK_LOC( LOC_F, oldfield2, nfield, IPT, IGOT_T_PACK(:,4), IGOT_T_CONST(:,4), IGOT_T_CONST_VALUE(:,4))
        IF ( use_volume_frac_T2 ) THEN
          CALL UNPACK_LOC( LOC_F, field3,  nfield, IPT, IGOT_T_PACK(:,5), IGOT_T_CONST(:,5), IGOT_T_CONST_VALUE(:,5))
          CALL UNPACK_LOC( LOC_F,oldfield3,nfield, IPT, IGOT_T_PACK(:,6), IGOT_T_CONST(:,6), IGOT_T_CONST_VALUE(:,6))
        else
            field3 = 1.0; oldfield3 = 1.0
        ENDIF

    END SUBROUTINE UNPACK_LOC_ALL





    !>     This subroutine counts then number of faces in the control volume space
    function CV_count_faces( Mdims, CV_ELE_TYPE, CV_GIdims) result(global_face)
      !
      ! Inputs/Outputs
      IMPLICIT NONE
      type(multi_dimensions), intent(in) :: Mdims
      INTEGER, intent( in ) :: CV_ELE_TYPE
      type( multi_GI_dimensions ), optional, intent(in) :: CV_GIdims

      ! Local variables
      type( multi_GI_dimensions ) :: GIdims
      INTEGER :: GLOBAL_FACE

        if (present(CV_GIdims)) then
            global_face=Mdims%totele * CV_GIdims%scvngi * 2
        else
            call retrieve_ngi( GIdims, Mdims, cv_ele_type, QUAD_OVER_WHOLE_ELE = .false. )
            global_face=Mdims%totele * GIdims%scvngi * 2
        end if

      return
    end function CV_COUNT_FACES


    !> We are on the boundary or next to another element. Determine CV_OTHER_LOC
    !> CVFEM_ON_FACE(CV_KLOC,GI)=.TRUE. if CV_KLOC is on the face that GI is centred on.
    !> Look for these nodes on the other elements.
    !> ELE2=0 also when we are between elements but are trying to integrate across
    !> the middle of a CV.
    SUBROUTINE FIND_OTHER_SIDE_FAST( CV_OTHER_LOC, CV_NLOC,INTEGRAT_AT_GI, &
        X_NLOC, X_NDGLN, &
        CV_SNLOC, CVFEM_ON_FACE, X_SHARE, ELE, ELE2,  &
        FINELE, COLELE, DISTCONTINUOUS_METHOD )
        IMPLICIT NONE
        INTEGER, intent( in ) :: CV_NLOC,  X_NLOC,  &
            &                   CV_SNLOC, ELE
        INTEGER, DIMENSION( : ), intent( in ) :: X_NDGLN
        LOGICAL, DIMENSION( : ), intent( in ) :: CVFEM_ON_FACE
        INTEGER, DIMENSION( : ), intent( in ) :: FINELE
        INTEGER, DIMENSION( : ), intent( in ) :: COLELE

        INTEGER, DIMENSION( : ), intent( inout ) :: CV_OTHER_LOC
        LOGICAL, DIMENSION( : ), intent( inout ) :: X_SHARE
        INTEGER, intent( inout ) :: ELE2
        LOGICAL, intent( inout ) :: INTEGRAT_AT_GI
        LOGICAL, intent( in ) :: DISTCONTINUOUS_METHOD
        ! Local variables
        INTEGER :: X_KLOC, X_NODK, X_NODK2, COUNT, ELE3, SUF_COUNT, CV_KLOC, CV_KLOC2

        !ewrite(3,*) 'In FIND_OTHER_SIDE'

        DO X_KLOC = 1, X_NLOC
            X_NODK = X_NDGLN( ( ELE - 1) * X_NLOC + X_KLOC )
            X_SHARE( X_NODK ) = CVFEM_ON_FACE( X_KLOC )
        END DO

        ELE3 = 0
        DO COUNT = FINELE( ELE ), FINELE( ELE + 1 ) - 1, 1
            ELE2 = COLELE( COUNT )
            SUF_COUNT = 0 ! See if we share the same nodes
            IF ( ELE2 /= ELE ) THEN
                DO X_KLOC = 1, X_NLOC
                    X_NODK = X_NDGLN( ( ELE2 - 1 ) * X_NLOC + X_KLOC )
                    IF ( X_SHARE( X_NODK ) ) SUF_COUNT = SUF_COUNT + 1
                END DO
            END IF
            IF( SUF_COUNT == CV_SNLOC ) THEN
                ELE3 = ELE2
                EXIT
            ENDIF
           !ewrite(3,*)'suf_count:', ele, ele2, suf_count, cv_snloc
        END DO
        ELE2 = ELE3

        DO X_KLOC = 1, X_NLOC
            X_NODK = X_NDGLN( ( ELE - 1 ) * X_NLOC + X_KLOC )
            X_SHARE( X_NODK ) = .FALSE.
        END DO


        ! Quit because there is no work to do here...
        IF(.NOT.DISTCONTINUOUS_METHOD) THEN
            IF(ELE2.NE.0) THEN ! this is not on the boundary of the domain.
                INTEGRAT_AT_GI=.FALSE.
                RETURN
            ENDIF
        ENDIF


        IF ( ( ELE2 /= 0 ) .AND. INTEGRAT_AT_GI ) THEN ! Determine CV_OTHER_LOC(CV_KLOC)
            CV_OTHER_LOC = 0
            DO CV_KLOC = 1, CV_NLOC
                IF ( CVFEM_ON_FACE( CV_KLOC ) ) THEN ! Find opposite local node
                    X_NODK = X_NDGLN( ( ELE - 1 ) * X_NLOC + CV_KLOC )
                    DO CV_KLOC2 = 1, CV_NLOC
                        X_NODK2 = X_NDGLN( ( ELE2 - 1 ) * X_NLOC + CV_KLOC2 )
                        IF( X_NODK2 == X_NODK ) THEN
                            CV_OTHER_LOC( CV_KLOC ) = CV_KLOC2
                            EXIT
                        ENDIF
                    END DO
                END IF
            END DO

        ELSE
            CV_OTHER_LOC = 0
        END IF

        RETURN

    END SUBROUTINE FIND_OTHER_SIDE_FAST


    !> We are on the boundary or next to another element. Determine CV_OTHER_LOC,
    !> U_OTHER_LOC.
    !> CVFEM_ON_FACE(CV_KLOC,GI)=.TRUE. if CV_KLOC is on the face that GI is centred on.
    !> Look for these nodes on the other elements.
    !> ELE2=0 also when we are between elements but are trying to integrate across
    !> the middle of a CV.
    SUBROUTINE FIND_OTHER_SIDE( CV_OTHER_LOC, CV_NLOC, U_OTHER_LOC, U_NLOC,  &
        MAT_OTHER_LOC, INTEGRAT_AT_GI, &
        X_NLOC, XU_NLOC, X_NDGLN, XU_NDGLN, &
        CV_SNLOC, CVFEM_ON_FACE, X_SHARE, ELE, ELE2,  &
        FINELE, COLELE, DISTCONTINUOUS_METHOD )
        IMPLICIT NONE
        INTEGER, intent( in ) :: CV_NLOC, U_NLOC, X_NLOC, XU_NLOC, &
            &                   CV_SNLOC, ELE
        INTEGER, DIMENSION( : ), intent( in ) :: X_NDGLN, XU_NDGLN
        LOGICAL, DIMENSION( : ), intent( in ) :: CVFEM_ON_FACE
        INTEGER, DIMENSION( : ), intent( in ) :: FINELE
        INTEGER, DIMENSION( : ), intent( in ) :: COLELE

        INTEGER, DIMENSION( : ), intent( inout ) :: CV_OTHER_LOC, U_OTHER_LOC, MAT_OTHER_LOC
        LOGICAL, DIMENSION( : ), intent( inout ) :: X_SHARE
        INTEGER, intent( inout ) :: ELE2
        LOGICAL, intent( inout ) :: INTEGRAT_AT_GI
        LOGICAL, intent( in ) :: DISTCONTINUOUS_METHOD
        ! Local variables
        INTEGER :: X_KLOC, X_NODK, X_NODK2, COUNT, ELE3, SUF_COUNT, CV_KLOC, CV_KLOC2, &
            &     U_KLOC, U_KLOC2,  XU_NODK, XU_NODK2

        !ewrite(3,*) 'In FIND_OTHER_SIDE'

        DO X_KLOC = 1, X_NLOC
            X_NODK = X_NDGLN( ( ELE - 1) * X_NLOC + X_KLOC )
            X_SHARE( X_NODK ) = CVFEM_ON_FACE( X_KLOC )
        END DO

        ELE3 = 0
        DO COUNT = FINELE( ELE ), FINELE( ELE + 1 ) - 1, 1
            ELE2 = COLELE( COUNT )
            SUF_COUNT = 0 ! See if we share the same nodes
            IF ( ELE2 /= ELE ) THEN
                DO X_KLOC = 1, X_NLOC
                    X_NODK = X_NDGLN( ( ELE2 - 1 ) * X_NLOC + X_KLOC )
                    IF ( X_SHARE( X_NODK ) ) SUF_COUNT = SUF_COUNT + 1
                END DO
            END IF
            IF( SUF_COUNT == CV_SNLOC ) THEN
                ELE3 = ELE2
                EXIT
            ENDIF
           !ewrite(3,*)'suf_count:', ele, ele2, suf_count, cv_snloc
        END DO
        ELE2 = ELE3

        DO X_KLOC = 1, X_NLOC
            X_NODK = X_NDGLN( ( ELE - 1 ) * X_NLOC + X_KLOC )
            X_SHARE( X_NODK ) = .FALSE.
        END DO


        ! Quit because there is no work to do here...
        IF(.NOT.DISTCONTINUOUS_METHOD) THEN
            IF(ELE2.NE.0) THEN ! this is not on the boundary of the domain.
                INTEGRAT_AT_GI=.FALSE.
                RETURN
            ENDIF
        ENDIF


        IF ( ( ELE2 /= 0 ) .AND. INTEGRAT_AT_GI ) THEN ! Determine CV_OTHER_LOC(CV_KLOC)
            CV_OTHER_LOC = 0
            DO CV_KLOC = 1, CV_NLOC
                IF ( CVFEM_ON_FACE( CV_KLOC ) ) THEN ! Find opposite local node
                    X_NODK = X_NDGLN( ( ELE - 1 ) * X_NLOC + CV_KLOC )
                    DO CV_KLOC2 = 1, CV_NLOC
                        X_NODK2 = X_NDGLN( ( ELE2 - 1 ) * X_NLOC + CV_KLOC2 )
                        IF( X_NODK2 == X_NODK ) THEN
                            CV_OTHER_LOC( CV_KLOC ) = CV_KLOC2
                            EXIT
                        ENDIF
                    END DO
                END IF
            END DO

            U_OTHER_LOC = 0 ! Determine U_OTHER_LOC(U_KLOC)
            if (.not.is_P0DGP1) then!XU_NDGLN not defined for P0DGP1
              ! Works for non constant and constant (XU_NLOC=1) vel basis functions...
              DO U_KLOC = 1, U_NLOC ! Find opposite local node
                  XU_NODK = XU_NDGLN( ( ELE - 1 ) * XU_NLOC + U_KLOC )
                  DO U_KLOC2 = 1, U_NLOC
                      XU_NODK2 = XU_NDGLN(( ELE2 - 1 ) * XU_NLOC + U_KLOC2 )
                      IF ( ( XU_NODK2 == XU_NODK ) .OR. ( XU_NLOC == 1 ) ) &
                          U_OTHER_LOC( U_KLOC ) = U_KLOC2
                  END DO
              END DO
            end if
            MAT_OTHER_LOC = CV_OTHER_LOC
        ELSE
            CV_OTHER_LOC = 0
            U_OTHER_LOC = 0
            MAT_OTHER_LOC = 0
        END IF

        RETURN

    END SUBROUTINE FIND_OTHER_SIDE

    !---------------------------------------------------------------------------
    !> @author Chris Pain, Pablo Salinas
    !> @brief Calls to generate the transport equation for the saturation. Embeded an FPI with backtracking method is uncluded
    !> Subroutine description:
    !> (1) determine FEMT (finite element wise) etc
    !>     from T (control volume wise)
    !> (2) (optional) calculate psi_int (area) and
    !>     psi_ave (barycentre) over each CV
    !>
    !>@param packed_state  ! local state data
    !>@param fempsi   ! finite element field data
    !>@param psi      ! finite volume field data
    !>@param Mdims        ! dimension data
    !>@param CV_GIdims ! gauss integer dimension data
    !>@param CV_funs   ! control volume shape function data
    !>@param Mspars       ! sparsity data
    !>@param ndgln             ! global numbering data
    !>@param igetct     ! whether to get CT matrix
    !>@param X              ! coordinates of the elements
    !>@param mass_ele      ! finite element mass
    !>@param mass_mn_pres  ! ??
    !>@param tracer field to be projected
    !>@param activate_limiters are the limiters on?
    !>@param psi_int ! control volume area
    !>@param psi_ave ! control volume barycentre
    SUBROUTINE PROJ_CV_TO_FEM(packed_state, &
        fempsi, psi, &
        Mdims, CV_GIdims, CV_funs, Mspars, ndgln, &
        igetct, X, mass_ele, mass_mn_pres, &
        tracer, psi_ave, psi_int, activate_limiters)


        implicit none

        !---------------------------------
        ! I/O variables
        !---------------------------------
        type(state_type) :: packed_state                                    ! local state data
        type(tensor_field_pointer), dimension(:), intent(inout) :: fempsi   ! finite element field data
        type(tensor_field_pointer), dimension(:), intent(inout) :: psi      ! finite volume field data
        type(multi_dimensions), intent(in) :: Mdims                         ! dimension data
        type(multi_GI_dimensions), intent(in) :: CV_GIdims                  ! gauss integer dimension data
        type(multi_shape_funs), intent(inout) :: CV_funs                    ! control volume shape function data
        type(multi_sparsities), intent(in) :: Mspars                        ! sparsity data
        type(multi_ndgln), intent(in) :: ndgln                              ! global numbering data
        integer, intent(in) :: igetct                                       ! whether to get CT matrix
        real, dimension(:,:), intent(in) :: X                               ! coordinates of the elements
        real, dimension(:), intent(inout) :: mass_ele                       ! finite element mass
        real, dimension(:), intent(inout) :: mass_mn_pres                   ! ??
        type(tensor_field), intent(in) :: tracer
        logical, optional, intent(in) :: activate_limiters
        ! the following two need to be changed to optional in the future
        type(vector_field_pointer), dimension(:), intent(inout) :: psi_int ! control volume area
        type(vector_field_pointer), dimension(:), intent(inout) :: psi_ave ! control volume barycentre

        !---------------------------------
        ! local variables
        !---------------------------------
        type (multi_dev_shape_funs) :: DevFuns
        integer :: cv_nodi, cv_nodj, COUNT
        integer :: iele, cv_iloc, cv_jloc, cv_gi, it                         ! loop variables
        real :: nn, nm, mn, mm
        type(scalar_field) :: cv_mass
        type(tensor_field), dimension(size(psi)) :: fempsi_rhs
        type(vector_field), dimension(size(psi_ave)) :: psi_ave_temp
        type(vector_field), dimension(size(psi_int)) :: psi_int_temp
        type(csr_sparsity), pointer :: sparsity
        logical :: do_not_project,  is_to_update

        !---------------------------------
        ! initialisation and allocation
        !---------------------------------
        !Currently hard-coded. This is not used for porous_media but it is used otherwise
        do_not_project =  .true.!<=DISABLED unless...
        !...limiters are active
        if (present(activate_limiters)) do_not_project = .not. activate_limiters .or. is_porous_media
        is_to_update = .not.associated(CV_funs%CV2FE%refcount)!I think this is only true after adapt and at the beginning
        if (.not. do_not_project) then
            do it=1,size(fempsi)
                call zero(fempsi(it)%ptr)
                call allocate(fempsi_rhs(it),psi(it)%ptr%mesh,"RHS",dim=psi(it)%ptr%dim)
                call zero(fempsi_rhs(it))
                ! call halo_update(psi(it)%ptr)!Fields should get here already updated
            end do
        end if
        if(is_to_update) then
            call allocate(cv_mass,psi(1)%ptr%mesh,'CV_mass')
            call zero(cv_mass)

            if(tracer%mesh%continuity<0) then
                psi_ave(1)%ptr%val = X(:,ndgln%x)
            else
                call set_all(psi_ave(1)%ptr,X)
            end if
            do it = 1,size(psi_ave)
                call allocate(psi_ave_temp(it),psi_ave(it)%ptr%dim,psi_ave(it)%ptr%mesh,"PsiAveTemp")
                call set(psi_ave_temp(it),psi_ave(it)%ptr)
                call zero(psi_ave(it)%ptr)
            end do

            call set(psi_int(1)%ptr,dim=1,val=1.0)
            do it = 1,size(psi_int)
                call allocate(psi_int_temp(it),psi_int(it)%ptr%dim,psi_int(it)%ptr%mesh,"PsiIntTemp")
                call set(psi_int_temp(it),psi_int(it)%ptr)
                call zero(psi_int(it)%ptr)
            end do
            !sprint_to_do we should not need to allocate this field unless .not. do_not_project
            sparsity=>extract_csr_sparsity(packed_state,"PressureMassMatrixSparsity")
            call allocate(CV_funs%CV2FE,sparsity,[1,1],name="ProjectionMatrix")
            call zero(CV_funs%CV2FE)
        end if
        if(igetct/=0) mass_mn_pres=0.0

        !---------------------------------
        ! projection
        !---------------------------------
        call allocate_multi_dev_shape_funs(CV_funs, DevFuns)

        Loop_Elements: do iele = 1, Mdims%totele
            ! calculate detwei,RA,NX,NY,NZ for the ith element
            call DETNLXR(iele, X, ndgln%x, CV_funs%cvweight, CV_funs%CVFEN, CV_funs%CVFENLX_ALL, DevFuns)

            mass_ele(iele) = DevFuns%volume

            Loop_CV_iLoc: do cv_iloc = 1, Mdims%cv_nloc
                cv_nodi = ndgln%cv((iele-1)*Mdims%cv_nloc+cv_iloc)

                Loop_CV_jLoc: do cv_jloc = 1, Mdims%cv_nloc
                    cv_nodj = ndgln%cv((iele-1)*Mdims%cv_nloc+cv_jloc)

                    nn = 0.0; nm = 0.0; mn = 0.0; mm = 0.0
                    do cv_gi = 1, CV_GIdims%cv_ngi
                        mn = mn+CV_funs%CVN(cv_iloc,cv_gi)*CV_funs%CVFEN(cv_jloc,cv_gi)*DevFuns%detwei(cv_gi)
                        if (is_to_update)  mm = mm+CV_funs%CVN(cv_iloc,cv_gi)*CV_funs%CVN(cv_jloc,cv_gi)*DevFuns%detwei(cv_gi)
                        if(is_to_update.and. .not. do_not_project) nn = nn+CV_funs%CVFEN(cv_iloc,cv_gi)*CV_funs%CVFEN(cv_jloc,cv_gi)*DevFuns%detwei(cv_gi)
                        if (.not. do_not_project) nm = nm+CV_funs%CVFEN(cv_iloc,cv_gi)*CV_funs%CVN(cv_jloc,cv_gi)*DevFuns%detwei(cv_gi)
                    end do


                        if(is_to_update.and. .not. do_not_project) call addto(CV_funs%CV2FE,1,1,cv_nodi,cv_nodj,nn)
                      if (.not. do_not_project) then
                        do it = 1, size(fempsi_rhs)
                            fempsi_rhs(it)%val(:,:,cv_nodi) = fempsi_rhs(it)%val(:,:,cv_nodi) &
                                +nm*psi(it)%ptr%val(:,:,cv_nodj)
                        end do
                    end if


                    if(igetct/=0) then
                        call PosInMat(COUNT,cv_nodi,cv_nodj,Mspars%CMC%fin,Mspars%CMC%col)
                        mass_mn_pres(COUNT) = mass_mn_pres(COUNT)+mn
                    end if

                    ! mass, barycentre and area of CVs
                    if(is_to_update) then
                        call addto(cv_mass,cv_nodi,mm)
                        do it = 1, size(psi_ave)
                            call addto(psi_ave(it)%ptr,node_number=cv_nodi,val=mn*psi_ave_temp(it)%val(:,cv_nodj))
                        end do
                        do it = 1, size(psi_int)
                            call addto(psi_int(it)%ptr,node_number=cv_nodi,val=mn*psi_int_temp(it)%val(:,cv_nodj))
                        end do
                    end if

                end do Loop_CV_jLoc
            end do Loop_CV_iLoc
        end do Loop_Elements

        !---------------------------------
        ! solving, updating & deallocating
        !---------------------------------
        ! update the halo information
        if(is_to_update) then
            call invert(cv_mass)
            do it = 1, size(psi_ave)
                call scale(psi_ave(it)%ptr,cv_mass)
            end do
        end if

        ! solve the petsc matrix
        if (present_and_true(activate_limiters)) then
          if(do_not_project) then
              do it = 1, size(fempsi)
                  call set(fempsi(it)%ptr,psi(it)%ptr)
              end do
          else
              do it = 1, size(fempsi)
                  ! call zero_non_owned(fempsi_rhs(it))!Use default solver for this
                  call petsc_solve(fempsi(it)%ptr,CV_funs%CV2FE,fempsi_rhs(it),option_path = '/solver_options/Linear_solver')
              end do
          end if
        end if

        ! deallocation
        call deallocate_multi_dev_shape_funs(DevFuns)

        if (.not. do_not_project) then
            do it = 1,size(fempsi_rhs)
                call deallocate(fempsi_rhs(it))
            end do
        end if
        if(is_to_update) then
            call deallocate(cv_mass)
            do it = 1,size(psi_ave_temp)
                call deallocate(psi_ave_temp(it))
            end do
            do it = 1,size(psi_int_temp)
                call deallocate(psi_int_temp(it))
            end do
        end if

        return

    END SUBROUTINE PROJ_CV_TO_FEM


    !> calculates derivatives of vector fields
    SUBROUTINE DG_DERIVS_ALL1( FEMT, FEMTOLD, &
        DTX_ELE, DTOLDX_ELE, &
        NDIM, NPHASE, NCOMP, TOTELE, CV_NDGLN, & ! ncomp = ndim here
        XCV_NDGLN, X_NLOC, X_NDGLN,&
        CV_NGI, CV_NLOC, CVWEIGHT, &
        N, NLX, NLY, NLZ, &
        X_N, X_NLX, X_NLY, X_NLZ, &
        X_NONODS, X, Y, Z, &
        NFACE, FACE_ELE, CV_SLOCLIST, X_SLOCLIST, CV_SNLOC, X_SNLOC, WIC_T_BC, SUF_T_BC, &
        SBCVNGI, SBCVFEN, SBWEIGH, &
        X_SBCVFEN, X_SBCVFENSLX, X_SBCVFENSLY, get_gradU, state, P0Mesh)

        ! calculates derivatives of vector fields
        IMPLICIT NONE

        INTEGER, intent( in ) :: NDIM, NPHASE, NCOMP, TOTELE, X_NLOC, CV_NGI, CV_NLOC, &
            X_NONODS, CV_SNLOC, X_SNLOC, SBCVNGI, NFACE
        REAL, DIMENSION( :, :, : ), intent( in ) :: FEMT, FEMTOLD
        REAL, DIMENSION( :, :, :, :, : ), intent( inout ) :: DTX_ELE, DTOLDX_ELE
        INTEGER, DIMENSION( : ), intent( in ) :: CV_NDGLN
        INTEGER, DIMENSION( : ), intent( in ) ::  X_NDGLN
        INTEGER, DIMENSION( : ), intent( in ) ::  XCV_NDGLN
        INTEGER, DIMENSION( :, :, : ), intent( in ) ::  WIC_T_BC
        REAL, DIMENSION( :, :, : ), intent( in ) ::  SUF_T_BC
        INTEGER, DIMENSION( :, : ), intent( in ) ::  CV_SLOCLIST
        INTEGER, DIMENSION( :, : ), intent( in ) ::  X_SLOCLIST
        INTEGER, DIMENSION( :, : ), intent( in ) ::  FACE_ELE
        REAL, DIMENSION( : ), intent( in ) :: CVWEIGHT
        REAL, DIMENSION( :, : ), intent( in ) :: N, NLX, NLY, NLZ
        REAL, DIMENSION( :, : ), intent( in ) :: X_N, X_NLX, X_NLY, X_NLZ
        REAL, DIMENSION( : ), intent( in ) :: X, Y, Z
        REAL, DIMENSION( :, : ), intent( in ) :: SBCVFEN
        REAL, DIMENSION( :, : ), intent( in ) :: X_SBCVFEN, X_SBCVFENSLX, X_SBCVFENSLY
        REAL, DIMENSION( : ), intent( in ) :: SBWEIGH
        LOGICAL, intent( in ) :: get_gradU
        TYPE( STATE_TYPE), DIMENSION( : ), intent( inout ) :: state
        logical, optional :: P0Mesh !> This is for when using the P0DGP1 element pair to substitute the method to find neighbours
        ! Local variables
        REAL, DIMENSION( CV_NLOC, CV_NLOC, TOTELE ) :: MASELE
        REAL, DIMENSION( NDIM, NCOMP, NPHASE, CV_NLOC, TOTELE ) :: VTX_ELE, VTOLDX_ELE
        LOGICAL, dimension(NCOMP, NPHASE) :: APPLYBC
        LOGICAL, PARAMETER :: DCYL = .FALSE.
        REAL, dimension( CV_NGI ) :: DETWEI, RA
        REAL, DIMENSION( NDIM, size(NLX,1), CV_NGI):: NX_ALL
        REAL, DIMENSION( NDIM, size(X_NLX,1),CV_NGI ) :: X_NX_ALL
        REAL :: VOLUME
        REAL, DIMENSION( CV_NLOC, CV_NLOC )  :: MASS, INV_MASS
        REAL, DIMENSION( NDIM, X_SNLOC ) :: XSL( 3, X_SNLOC ), SNORMXN( 3, SBCVNGI ), SDETWE( SBCVNGI )
        INTEGER  :: SLOC2LOC( CV_SNLOC ), X_SLOC2LOC( X_SNLOC ), ILOC_OTHER_SIDE( CV_SNLOC )
        REAL :: NN, NNX( NDIM ), NORMX( 3 ), SAREA, NRBC, RTBC, VLM_NORX( NDIM )
        INTEGER :: ELE, CV_ILOC, CV_JLOC, CV_NODI, CV_NODJ, CV_ILOC2, &
            CV_INOD, CV_INOD2, CV_JLOC2, CV_NODJ2, &
            CV_SILOC, CV_SJLOC, CV_SJLOC2, ELE2, IFACE, IPHASE, SELE2, SUF_CV_SJ2, &
            X_INOD, X_SILOC, X_ILOC, ICOMP, IDIM, STAT
        INTEGER, PARAMETER :: WIC_T_BC_DIRICHLET = 1
        TYPE( TENSOR_FIELD ), POINTER :: GRADU

        ewrite(3,*)'in DG_DERIVS'

        DTX_ELE = 0.0 ; DTOLDX_ELE = 0.0
        MASELE = 0.0 ;VTX_ELE = 0.0;  VTOLDX_ELE = 0.0

        Loop_Elements1: DO ELE = 1, TOTELE

            ! Calculate DETWEI,RA,NX,NY,NZ for element ELE
            CALL DETNLXR_PLUS_U( ELE, X, Y, Z, X_NDGLN, TOTELE, X_NONODS, &
                X_NLOC, X_NLOC, CV_NGI, &
                X_N, X_NLX, X_NLY, X_NLZ, CVWEIGHT, DETWEI, RA, VOLUME, NDIM == 1, NDIM == 3, .false., &
                X_NX_ALL, &
                CV_NLOC, NLX, NLY, NLZ, NX_ALL)
            Loop_CV_ILOC: DO CV_ILOC = 1, CV_NLOC

                CV_NODI = CV_NDGLN( ( ELE - 1 ) * CV_NLOC + CV_ILOC )

                Loop_CV_JLOC: DO CV_JLOC = 1, CV_NLOC

                    CV_NODJ = CV_NDGLN( ( ELE - 1 ) * CV_NLOC + CV_JLOC )

                    NN  = SUM( N( CV_ILOC, : ) * N(  CV_JLOC, : ) * DETWEI )
                    NNX = MATMUL( NX_ALL( :, CV_JLOC, : ), N( CV_ILOC, : )  * DETWEI )

                    MASELE( CV_ILOC, CV_JLOC, ELE) = MASELE( CV_ILOC, CV_JLOC, ELE ) + NN

                    DO IPHASE = 1, NPHASE
                        DO ICOMP = 1, NCOMP
                            VTX_ELE( :, ICOMP, IPHASE, CV_ILOC, ELE ) = &
                                VTX_ELE( :, ICOMP, IPHASE, CV_ILOC, ELE ) &
                                + NNX (:) * FEMT( ICOMP, IPHASE, CV_NODJ )

                            VTOLDX_ELE( :, ICOMP, IPHASE, CV_ILOC, ELE ) = &
                                VTX_ELE( :, ICOMP, IPHASE, CV_ILOC, ELE ) &
                                + NNX (:) * FEMTOLD( ICOMP, IPHASE, CV_NODJ )
                        END DO
                    END DO

                END DO Loop_CV_JLOC

            END DO Loop_CV_ILOC

        END DO Loop_Elements1


        Loop_Elements2: DO ELE = 1, TOTELE

            Between_Elements_And_Boundary: DO IFACE = 1, NFACE
                ELE2 = FACE_ELE( IFACE, ELE )
                SELE2 = MAX( 0, - ELE2 )
                ELE2 = MAX( 0, + ELE2 )
                !ewrite(3,*)'FACE_ELE( 1, ELE ),FACE_ELE( 2, ELE ):',FACE_ELE( 1, ELE ),FACE_ELE( 2, ELE )

                ! The surface nodes on element face IFACE.
                SLOC2LOC( : ) = CV_SLOCLIST( IFACE, : )
                X_SLOC2LOC( : ) = X_SLOCLIST( IFACE, : )

                ! Form approximate surface normal (NORMX,NORMY,NORMZ)
                CALL DGSIMPLNORM( ELE, X_SLOC2LOC, X_NLOC, X_SNLOC, X_NDGLN, &
                    X, Y, Z, NORMX( 1 ), NORMX( 2 ), NORMX( 3 ) )

                ! Recalculate the normal...
                DO X_SILOC = 1, X_SNLOC
                    X_ILOC = X_SLOC2LOC( X_SILOC )
                    X_INOD = X_NDGLN(( ELE - 1 ) * X_NLOC + X_ILOC )
                    if (NDIM >= 1) XSL( 1, X_SILOC ) = X( X_INOD )
                    if (NDIM >= 2) XSL( 2, X_SILOC ) = Y( X_INOD )
                    if (NDIM >= 3) XSL( 3, X_SILOC ) = Z( X_INOD )
                END DO

                CALL DGSDETNXLOC2(X_SNLOC, SBCVNGI, &
                    XSL( 1, : ), XSL( 2, : ), XSL( 3, : ), &
                    X_SBCVFEN, X_SBCVFENSLX, X_SBCVFENSLY, SBWEIGH, SDETWE, SAREA, &
                    (NDIM==1), (NDIM==3), (NDIM==-2), &
                    SNORMXN( 1, : ), SNORMXN( 2, : ), SNORMXN( 3, : ), &
                    NORMX( 1 ), NORMX( 2 ), NORMX( 3 ) )

                IF ( SELE2 == 0 ) THEN
                    ! Calculate the nodes on the other side of the face:
                    if (present_and_true(P0Mesh)) then
                      ILOC_OTHER_SIDE = 1
                    else
                      DO CV_SILOC = 1, CV_SNLOC
                          CV_ILOC = SLOC2LOC( CV_SILOC )
                          CV_INOD = XCV_NDGLN(( ELE - 1 ) * CV_NLOC + CV_ILOC )

                          DO CV_ILOC2 = 1, CV_NLOC
                              CV_INOD2 = XCV_NDGLN(( ELE2 - 1 ) * CV_NLOC + CV_ILOC2 )

                              IF( CV_INOD2 == CV_INOD ) ILOC_OTHER_SIDE( CV_SILOC ) = CV_ILOC2
                          END DO
                      END DO
                    end if
                    APPLYBC = (ELE /= ELE2) .AND. (ELE2 /= 0)

                ELSE
                    APPLYBC = ( WIC_T_BC( :, :, SELE2 ) == WIC_T_BC_DIRICHLET )
                END IF

                DO CV_SILOC = 1, CV_SNLOC
                    CV_ILOC = SLOC2LOC( CV_SILOC )
                    DO CV_SJLOC = 1, CV_SNLOC
                        CV_JLOC = SLOC2LOC( CV_SJLOC )
                        CV_NODJ = CV_NDGLN( (ELE-1)*CV_NLOC + CV_JLOC )
                        IF ( SELE2 /= 0 ) THEN
                            CV_JLOC2 = CV_JLOC
                            CV_SJLOC2 = CV_SJLOC
                            CV_NODJ2 = CV_NODJ
                            SUF_CV_SJ2 = CV_SJLOC + CV_SNLOC * ( SELE2 - 1 )
                            NRBC = 0.0
                        ELSE
                            CV_JLOC2 = ILOC_OTHER_SIDE( CV_SJLOC )
                            CV_NODJ2 = CV_NDGLN( (ELE2-1)*CV_NLOC + CV_JLOC2 )
                            NRBC = 1.0
                        END IF

                        ! Have a surface integral on element boundary...
                        VLM_NORX(:) = MATMUL( SNORMXN( 1:NDIM, : ), &
                            SDETWE(:) * SBCVFEN( CV_SILOC, : ) * SBCVFEN( CV_SJLOC, : ) )

                        ! add diffusion term...
                        DO IPHASE = 1, NPHASE
                            DO ICOMP = 1, NCOMP
                                IF ( APPLYBC( ICOMP, IPHASE ) ) THEN

                                    IF ( SELE2 /= 0 ) THEN
                                        IF ( WIC_T_BC( ICOMP, IPHASE, SELE2 ) == WIC_T_BC_DIRICHLET ) THEN

                                            RTBC = SUF_T_BC( ICOMP, IPHASE, CV_SJLOC2 + CV_SNLOC * ( SELE2 - 1 ) )

                                            VTX_ELE( :, ICOMP, IPHASE, CV_ILOC, ELE ) = VTX_ELE( :, ICOMP, IPHASE, CV_ILOC, ELE ) &
                                                - VLM_NORX(:) * 0.5 * ( FEMT( ICOMP, IPHASE, CV_NODJ ) - RTBC  )

                                            VTOLDX_ELE( :, ICOMP, IPHASE, CV_ILOC, ELE ) = VTOLDX_ELE( :, ICOMP, IPHASE, CV_ILOC, ELE ) &
                                                - VLM_NORX(:) * 0.5 * ( FEMTOLD( ICOMP, IPHASE, CV_NODJ ) - RTBC  )

                                        END IF
                                    ELSE
                                        VTX_ELE(:, ICOMP, IPHASE, CV_ILOC, ELE ) = &
                                            VTX_ELE( :, ICOMP, IPHASE, CV_ILOC, ELE ) &
                                            - VLM_NORX(:) * 0.5 * ( FEMT( ICOMP, IPHASE, CV_NODJ ) - FEMT( ICOMP, IPHASE, CV_NODJ2 )  )
                                        VTOLDX_ELE( :, ICOMP, IPHASE, CV_ILOC, ELE ) = &
                                            VTX_ELE( :, ICOMP, IPHASE, CV_ILOC, ELE ) &
                                            - VLM_NORX(:) * 0.5 * ( FEMTOLD( ICOMP, IPHASE, CV_NODJ ) - FEMTOLD( ICOMP, IPHASE, CV_NODJ2 )  )

                                    END IF

                                END IF
                            END DO
                        END DO
                    END DO

                END DO

            END DO Between_Elements_And_Boundary


        END DO Loop_Elements2


        Loop_Elements3: DO ELE = 1, TOTELE

            MASS( :, : ) = MASELE( :, :, ELE )
            CALL MATDMATINV( MASS, INV_MASS, CV_NLOC )

            FORALL ( IDIM = 1:NDIM, ICOMP = 1:NCOMP, IPHASE = 1:NPHASE )

                DTX_ELE( ICOMP, IDIM, IPHASE, :, ELE ) = MATMUL( INV_MASS( :, : ), VTX_ELE( IDIM, ICOMP, IPHASE, :, ELE ) )
                DTOLDX_ELE( ICOMP, IDIM, IPHASE, :, ELE ) = MATMUL( INV_MASS( :, : ) , VTOLDX_ELE( IDIM, ICOMP, IPHASE, :, ELE ) )

            END FORALL

        END DO Loop_Elements3

        ! set gradU
        if ( get_gradU ) then
           do iphase = 1, nphase
              gradU => extract_tensor_field( state( iphase ), "gradU", stat )
              if ( stat == 0 ) then
                 do ele = 1, totele
                    do cv_iloc = 1, cv_nloc
                       cv_nodi = cv_ndgln( ( ele - 1 ) * cv_nloc + cv_iloc )
                       gradU%val( :, :, cv_nodi ) = dtx_ele( :, :, iphase, cv_iloc, ele )
                    end do
                 end do
              end if
           end do
        end if


        ewrite(3,*)'about to leave DG_DERIVS'

        RETURN

    END SUBROUTINE DG_DERIVS_ALL1

    !> Computes the derivatives of vector fields
    SUBROUTINE DG_DERIVS_ALL2( FEMT, FEMTOLD, &
        DTX_ELE, DTOLDX_ELE, &
        NDIM, NPHASE, TOTELE, CV_NDGLN, &
        XCV_NDGLN, X_NLOC, X_NDGLN,&
        CV_NGI, CV_NLOC, CVWEIGHT, &
        N, NLX, NLY, NLZ, &
        X_N, X_NLX, X_NLY, X_NLZ, &
        X_NONODS, X, Y, Z, &
        NFACE, FACE_ELE, CV_SLOCLIST, X_SLOCLIST, CV_SNLOC, X_SNLOC, WIC_T_BC, SUF_T_BC, &
        SBCVNGI, SBCVFEN, SBWEIGH, &
        X_SBCVFEN, X_SBCVFENSLX, X_SBCVFENSLY, P0Mesh)

        ! determine FEMT (finite element wise) etc from T (control volume wise)
        IMPLICIT NONE

        INTEGER, intent( in ) :: NDIM, NPHASE, TOTELE, X_NLOC, CV_NGI, CV_NLOC, &
            &                   X_NONODS, CV_SNLOC, X_SNLOC, SBCVNGI, NFACE
        REAL, DIMENSION( :, : ), intent( in ) :: FEMT, FEMTOLD
        REAL, DIMENSION( :, :, :, : ), intent( inout ) :: DTX_ELE, DTOLDX_ELE
        INTEGER, DIMENSION( : ), intent( in ) :: CV_NDGLN
        INTEGER, DIMENSION( : ), intent( in ) ::  X_NDGLN
        INTEGER, DIMENSION( : ), intent( in ) ::  XCV_NDGLN
        INTEGER, DIMENSION( :,  :, : ), intent( in ) ::  WIC_T_BC
        REAL, DIMENSION( :, :, : ), intent( in ) ::  SUF_T_BC
        INTEGER, DIMENSION( :, : ), intent( in ) ::  CV_SLOCLIST
        INTEGER, DIMENSION( :, : ), intent( in ) ::  X_SLOCLIST
        INTEGER, DIMENSION( :, : ), intent( in ) ::  FACE_ELE
        REAL, DIMENSION( : ), intent( in ) :: CVWEIGHT
        REAL, DIMENSION( :, : ), intent( in ) :: N, NLX, NLY, NLZ
        REAL, DIMENSION( :, : ), intent( in ) :: X_N, X_NLX, X_NLY, X_NLZ
        REAL, DIMENSION( : ), intent( in ) :: X, Y, Z
        REAL, DIMENSION( :, : ), intent( in ) :: SBCVFEN
        REAL, DIMENSION( :, : ), intent( in ) :: X_SBCVFEN, X_SBCVFENSLX, X_SBCVFENSLY
        REAL, DIMENSION( : ), intent( in ) :: SBWEIGH
        logical, optional :: P0Mesh !> This is for when using the P0DGP1 element pair to substitute the method to find neighbours
        ! Local variables
        REAL, DIMENSION( CV_NLOC, CV_NLOC, TOTELE ) :: MASELE
        REAL, DIMENSION( NDIM, NPHASE, CV_NLOC, TOTELE ) :: VTX_ELE, VTOLDX_ELE
        LOGICAL :: APPLYBC( NPHASE )
        REAL, dimension( CV_NGI ) :: DETWEI, RA
        REAL, DIMENSION( NDIM, size(NLX,1), CV_NGI):: NX_ALL
        REAL, DIMENSION( NDIM, size(X_NLX,1),CV_NGI ) :: X_NX_ALL
        REAL :: VOLUME
        REAL, DIMENSION( CV_NLOC, CV_NLOC )  :: MASS, INV_MASS
        REAL :: XSL( 3, X_SNLOC )
        REAL :: SNORMXN( 3, SBCVNGI )   ! Needs to be at least 3 dims to be used in determinant calculation
        REAL :: NORMX( 3 )
        REAL :: SDETWE( SBCVNGI )
        INTEGER  :: SLOC2LOC( CV_SNLOC ), X_SLOC2LOC( X_SNLOC ), ILOC_OTHER_SIDE( CV_SNLOC )
        REAL :: NN, NNX( NDIM ), SAREA, NRBC, RTBC, VLM_NORX( NDIM )
        INTEGER :: ELE, CV_ILOC, CV_JLOC, CV_NODI, CV_NODJ, CV_ILOC2, &
            CV_INOD, CV_INOD2, CV_JLOC2, CV_NODJ2, &
            CV_SILOC, CV_SJLOC, CV_SJLOC2, ELE2, IFACE, IPHASE, SELE2, SUF_CV_SJ2, &
            X_INOD, X_SILOC, X_ILOC, IDIM, igi

        ewrite(3,*)'in DG_DERIVS'

        DTX_ELE = 0.0 ; DTOLDX_ELE = 0.0
        MASELE = 0.0 ; VTX_ELE = 0.0 ; VTOLDX_ELE = 0.0

        !DCYL = .FALSE.
        Loop_Elements1: DO ELE = 1, TOTELE

            ! Calculate DETWEI,RA,NX,NY,NZ for element ELE
            CALL DETNLXR_PLUS_U( ELE, X, Y, Z, X_NDGLN, TOTELE, X_NONODS, &
                X_NLOC, X_NLOC, CV_NGI, &
                X_N, X_NLX, X_NLY, X_NLZ, CVWEIGHT, DETWEI, RA, VOLUME, NDIM == 1, NDIM == 3, .false., &
                X_NX_ALL, &
                CV_NLOC, NLX, NLY, NLZ, NX_ALL)


            Loop_CV_ILOC: DO CV_ILOC = 1, CV_NLOC

                CV_NODI = CV_NDGLN( ( ELE - 1 ) * CV_NLOC + CV_ILOC )

                Loop_CV_JLOC: DO CV_JLOC = 1, CV_NLOC

                    CV_NODJ = CV_NDGLN( ( ELE - 1 ) * CV_NLOC + CV_JLOC )

                    NN  = SUM( N( CV_ILOC, : ) * N(  CV_JLOC, : ) * DETWEI )
                    ! NNX = MATMUL( NX_ALL( :, CV_JLOC, : ), N( CV_ILOC, : )  * DETWEI )
                    NNX = 0.
                    do idim = 1 , NDIM
                        do igi = 1, CV_NGI
                            NNX(idim) = NNX(idim) + NX_ALL( idim, CV_JLOC, igi )* N( CV_ILOC, igi )  * DETWEI(igi)
                        end do
                    end do
                    MASELE( CV_ILOC, CV_JLOC, ELE) = MASELE( CV_ILOC, CV_JLOC, ELE ) + NN

                    DO IPHASE = 1, NPHASE
                        VTX_ELE( :, IPHASE, CV_ILOC, ELE ) = &
                            VTX_ELE( :, IPHASE, CV_ILOC, ELE ) &
                            + NNX (:) * FEMT( IPHASE, CV_NODJ )

                        VTOLDX_ELE( :, IPHASE, CV_ILOC, ELE ) = &
                            VTOLDX_ELE( :, IPHASE, CV_ILOC, ELE ) &
                            + NNX (:) * FEMTOLD( IPHASE, CV_NODJ )
                    END DO

                END DO Loop_CV_JLOC

            END DO Loop_CV_ILOC

        END DO Loop_Elements1


        Loop_Elements2: DO ELE = 1, TOTELE

            Between_Elements_And_Boundary: DO IFACE = 1, NFACE
                ELE2 = FACE_ELE( IFACE, ELE )
                SELE2 = MAX( 0, - ELE2 )
                ELE2 = MAX( 0, + ELE2 )

                ! The surface nodes on element face IFACE.
                SLOC2LOC( : ) = CV_SLOCLIST( IFACE, : )
                X_SLOC2LOC( : ) = X_SLOCLIST( IFACE, : )

                ! Form approximate surface normal (NORMX,NORMY,NORMZ)
                CALL DGSIMPLNORM( ELE, X_SLOC2LOC, X_NLOC, X_SNLOC, X_NDGLN, &
                    X, Y, Z, NORMX( 1 ), NORMX( 2 ), NORMX( 3 ) )

                ! Recalculate the normal...
                DO X_SILOC = 1, X_SNLOC
                    X_ILOC = X_SLOC2LOC( X_SILOC )
                    X_INOD = X_NDGLN(( ELE - 1 ) * X_NLOC + X_ILOC )
                    if (NDIM >= 1) XSL( 1, X_SILOC ) = X( X_INOD )
                    if (NDIM >= 2) XSL( 2, X_SILOC ) = Y( X_INOD )
                    if (NDIM >= 3) XSL( 3, X_SILOC ) = Z( X_INOD )
                END DO

                ! Calculation of the norms and determinant
                CALL DGSDETNXLOC2(X_SNLOC, SBCVNGI, &
                    XSL( 1, : ), XSL( 2, : ), XSL( 3, : ), &
                    X_SBCVFEN, X_SBCVFENSLX, X_SBCVFENSLY, SBWEIGH, SDETWE, SAREA, &
                    (NDIM==1), (NDIM==3), (NDIM==-2), &
                    SNORMXN( 1, : ), SNORMXN( 2, : ), SNORMXN( 3, : ), &
                    NORMX( 1 ), NORMX( 2 ), NORMX( 3 ) )

                IF ( SELE2 == 0 ) THEN
                    ! Calculate the nodes on the other side of the face:
                    if (present_and_true(P0Mesh)) then
                      ILOC_OTHER_SIDE = 1
                    else
                      DO CV_SILOC = 1, CV_SNLOC
                          CV_ILOC = SLOC2LOC( CV_SILOC )
                          CV_INOD = XCV_NDGLN(( ELE - 1 ) * CV_NLOC + CV_ILOC )

                          DO CV_ILOC2 = 1, CV_NLOC
                              CV_INOD2 = XCV_NDGLN(( ELE2 - 1 ) * CV_NLOC + CV_ILOC2 )

                              IF( CV_INOD2 == CV_INOD ) ILOC_OTHER_SIDE( CV_SILOC ) = CV_ILOC2
                          END DO
                      END DO
                    end if
                    APPLYBC = (ELE /= ELE2) .AND. (ELE2 /= 0)

                ELSE
                    APPLYBC = ( WIC_T_BC( 1, 1:nphase, SELE2 ) == WIC_T_BC_DIRICHLET )
                END IF



                DO CV_SILOC = 1, CV_SNLOC
                    CV_ILOC = SLOC2LOC( CV_SILOC )
                    DO CV_SJLOC = 1, CV_SNLOC
                        CV_JLOC = SLOC2LOC( CV_SJLOC )
                        CV_NODJ = CV_NDGLN( (ELE-1)*CV_NLOC + CV_JLOC )
                        IF ( SELE2 /= 0 ) THEN
                            CV_JLOC2 = CV_JLOC
                            CV_SJLOC2 = CV_SJLOC
                            CV_NODJ2 = CV_NODJ
                            SUF_CV_SJ2 = CV_SJLOC + CV_SNLOC * ( SELE2 - 1 )
                            NRBC = 0.0
                        ELSE
                            CV_JLOC2 = ILOC_OTHER_SIDE( CV_SJLOC )
                            CV_NODJ2 = CV_NDGLN( (ELE2-1)*CV_NLOC + CV_JLOC2 )
                            NRBC = 1.0
                        END IF

                        ! Have a surface integral on element boundary...
                        ! VLM_NORX(:) = MATMUL( SNORMXN( :, : ), &
                        !     SDETWE(:) * SBCVFEN( CV_SILOC, : ) * SBCVFEN( CV_SJLOC, : ) )
                        VLM_NORX = 0.
                        do idim = 1 , NDIM
                            do igi = 1, SBCVNGI
                                VLM_NORX(idim) = VLM_NORX(idim) + SNORMXN( idim, igi ) * &
                                    SDETWE(igi) * SBCVFEN( CV_SILOC, igi ) * SBCVFEN( CV_SJLOC, igi )
                            end do
                        end do
                        ! add diffusion term...
                        DO IPHASE = 1, NPHASE
                            IF ( APPLYBC( IPHASE ) ) THEN

                                VTX_ELE( :, IPHASE, CV_ILOC, ELE ) = &
                                    VTX_ELE( :, IPHASE, CV_ILOC, ELE ) &
                                    - VLM_NORX(:) * 0.5 * ( FEMT( IPHASE, CV_NODJ ) - FEMT( IPHASE, CV_NODJ2 ) * NRBC )
                                VTOLDX_ELE( :, IPHASE, CV_ILOC, ELE ) = &
                                    VTOLDX_ELE( :, IPHASE, CV_ILOC, ELE ) &
                                    - VLM_NORX(:) * 0.5 * ( FEMTOLD( IPHASE, CV_NODJ ) - FEMTOLD( IPHASE, CV_NODJ2 ) * NRBC )

                                IF ( SELE2 /= 0 ) THEN
                                    IF ( WIC_T_BC(1,  IPHASE, SELE2 ) == WIC_T_BC_DIRICHLET ) THEN

                                        RTBC = SUF_T_BC( 1,IPHASE, CV_SJLOC2+ CV_SNLOC*( SELE2-1) )

                                        VTX_ELE( :, IPHASE, CV_ILOC, ELE ) = VTX_ELE( :, IPHASE, CV_ILOC, ELE ) &
                                            + VLM_NORX(:) * 0.5 * RTBC
                                        VTOLDX_ELE( :, IPHASE, CV_ILOC, ELE ) = VTOLDX_ELE( :, IPHASE, CV_ILOC, ELE ) &
                                            + VLM_NORX(:) * 0.5 * RTBC

                                    END IF
                                END IF
                            END IF
                        END DO
                    END DO
                END DO

            END DO Between_Elements_And_Boundary

        END DO Loop_Elements2


        Loop_Elements3: DO ELE = 1, TOTELE

            MASS( :, : ) = MASELE( :, :, ELE )
            INV_MASS=MASS
            !       CALL MATDMATINV( MASS, INV_MASS, CV_NLOC )
            CALL INVERT( INV_MASS )

            FORALL ( IDIM = 1:NDIM, IPHASE = 1:NPHASE )

                DTX_ELE( IDIM, IPHASE, :, ELE ) = MATMUL( INV_MASS( :, : ), VTX_ELE( IDIM, IPHASE, :, ELE ) )
                DTOLDX_ELE( IDIM, IPHASE, :, ELE ) = MATMUL( INV_MASS( :, : ) , VTOLDX_ELE( IDIM, IPHASE, :, ELE ) )

            END FORALL

        END DO Loop_Elements3

        ewrite(3,*)'about to leave DG_DERIVS'

    END SUBROUTINE DG_DERIVS_ALL2


    !> This sub calculates the effective diffusion coefficientd DIFF_COEF_DIVDX, DIFF_COEFOLD_DIVDX
    !> based on a non-linear method and a non-oscillating scheme.
    !> It requires the derivatives of the field obtained using DG_DERIVS_ALL
    !> @ref DG_DERIVS_ALL
    SUBROUTINE DIFFUS_CAL_COEFF(DIFF_COEF_DIVDX, DIFF_COEFOLD_DIVDX,  &
        CV_NLOC, MAT_NLOC, NPHASE, MAT_NDGLN, &
        SMATFEN, SCVFEN, GI, NDIM, TDIFFUSION, &
        HDC, &
        T_CV_NODJ, T_CV_NODI, &
        TOLD_CV_NODJ, TOLD_CV_NODI, &
        ELE, ELE2, CVNORMX_ALL,  &
        LOC_DTX_ELE_ALL, LOC_DTOLDX_ELE_ALL, LOC2_DTX_ELE_ALL, LOC2_DTOLDX_ELE_ALL, &
        LOC_WIC_T_BC, CV_OTHER_LOC, MAT_OTHER_LOC, CV_SNLOC, CV_SLOC2LOC, &
        on_domain_boundary, between_elements, has_anisotropic_diffusivity )
        IMPLICIT NONE
        INTEGER, intent( in ) :: CV_NLOC, MAT_NLOC, NPHASE, &
            &                    GI, NDIM, ELE, ELE2, &
            &                    CV_SNLOC
        REAL, intent( in ) :: HDC
        LOGICAL, intent( in ) :: on_domain_boundary, between_elements, has_anisotropic_diffusivity
        REAL, DIMENSION( NPHASE ), intent( in ) :: T_CV_NODJ, T_CV_NODI, &
            &                                     TOLD_CV_NODJ, TOLD_CV_NODI
        REAL, DIMENSION( NPHASE ), intent( inout ) :: DIFF_COEF_DIVDX, DIFF_COEFOLD_DIVDX
        INTEGER, DIMENSION( : ), intent( in ) :: MAT_NDGLN
        INTEGER, DIMENSION( : ), intent( in ) :: CV_SLOC2LOC
        INTEGER, DIMENSION( NPHASE ), intent( in ) :: LOC_WIC_T_BC
        INTEGER, DIMENSION( : ), intent( in ) :: CV_OTHER_LOC
        INTEGER, DIMENSION( : ), intent( in ) :: MAT_OTHER_LOC
        REAL, DIMENSION( :, : ), intent( in ) :: SMATFEN
        REAL, DIMENSION( :, : ), intent( in ) :: SCVFEN
        REAL, DIMENSION( :, :, :, : ), intent( in ) :: TDIFFUSION
        REAL, DIMENSION( NDIM, NPHASE, CV_NLOC ), intent( in ) :: LOC_DTX_ELE_ALL, LOC_DTOLDX_ELE_ALL, LOC2_DTX_ELE_ALL, LOC2_DTOLDX_ELE_ALL
        REAL, DIMENSION( : ), intent( in ) :: CVNORMX_ALL

        ! local variables

        ! DIFF_MIN_FRAC is the fraction of the standard diffusion coefficient to use
        ! in the non-linear diffusion scheme. DIFF_MAX_FRAC is the maximum fraction.
        REAL, PARAMETER :: DIFF_MIN_FRAC = 0.05, DIFF_MAX_FRAC = 20.0
        REAL :: COEF
        INTEGER :: CV_KLOC, CV_KLOC2, MAT_KLOC, MAT_KLOC2, MAT_NODK, MAT_NODK2, IPHASE, CV_SKLOC, idim, jdim
        LOGICAL :: ZER_DIFF
        REAL, DIMENSION ( NDIM, NPHASE ) :: DTDX_GI_ALL, DTOLDDX_GI_ALL, DTDX_GI2_ALL, DTOLDDX_GI2_ALL
        REAL, DIMENSION ( NPHASE ) :: N_DOT_DKDT_ALL, N_DOT_DKDTOLD_ALL, N_DOT_DKDT2_ALL, N_DOT_DKDTOLD2_ALL
        REAL, DIMENSION ( NPHASE ) :: DIFF_STAND_DIVDX_ALL, DIFF_STAND_DIVDX2_ALL
        REAL, DIMENSION ( NDIM, NDIM, NPHASE ) :: DIFF_GI, DIFF_GI2

        ZER_DIFF = .FALSE.
        IF ( on_domain_boundary ) ZER_DIFF = ANY ( LOC_WIC_T_BC /= WIC_T_BC_DIRICHLET )

        Cond_ZerDiff: IF ( ZER_DIFF ) THEN

            DIFF_COEF_DIVDX = 0.0
            DIFF_COEFOLD_DIVDX = 0.0

        ELSE

            DTDX_GI_ALL = 0.0 ; DTOLDDX_GI_ALL = 0.0
            DO CV_KLOC = 1, CV_NLOC
                DTDX_GI_ALL = DTDX_GI_ALL + SCVFEN( CV_KLOC, GI ) * LOC_DTX_ELE_ALL( :, :, CV_KLOC )
                DTOLDDX_GI_ALL = DTOLDDX_GI_ALL + SCVFEN( CV_KLOC, GI ) * LOC_DTOLDX_ELE_ALL( :, :, CV_KLOC )
            END DO

            DIFF_GI = 0.0
            if (has_anisotropic_diffusivity) then
                DO MAT_KLOC = 1, MAT_NLOC
                    MAT_NODK = MAT_NDGLN( ( ELE - 1 ) * MAT_NLOC + MAT_KLOC )
                    forall (iphase = 1:nphase, idim = 1:ndim, jdim =1:ndim)
                        DIFF_GI( idim, jdim, IPHASE ) = DIFF_GI( idim, jdim, IPHASE ) &
                        + SMATFEN( MAT_KLOC, GI ) * TDIFFUSION( MAT_NODK, idim, jdim, IPHASE )
                    end forall
                END DO
                DIFF_GI = MAX( 0.0, DIFF_GI )
            else!if not anisotropic avoid tensor multiplications
                DO MAT_KLOC = 1, MAT_NLOC
                    MAT_NODK = MAT_NDGLN( ( ELE - 1 ) * MAT_NLOC + MAT_KLOC )
                    forall (iphase = 1:nphase, idim = 1:ndim)
                        DIFF_GI( idim, idim, IPHASE ) = DIFF_GI( idim, idim, IPHASE ) &
                        + SMATFEN( MAT_KLOC, GI ) * TDIFFUSION( MAT_NODK, idim, idim, IPHASE )
                    end forall
                END DO
            end if
            DIFF_GI = MAX( 0.0, DIFF_GI )

            DO IPHASE = 1, NPHASE
                N_DOT_DKDT_ALL( IPHASE ) = DOT_PRODUCT( CVNORMX_ALL, MATMUL( DIFF_GI( :, :, IPHASE ), DTDX_GI_ALL( :, IPHASE ) ) )
                N_DOT_DKDTOLD_ALL( IPHASE ) = DOT_PRODUCT( CVNORMX_ALL, MATMUL( DIFF_GI( :, :, IPHASE ), DTOLDDX_GI_ALL( :, IPHASE ) ) )

                COEF = DOT_PRODUCT( CVNORMX_ALL, MATMUL( DIFF_GI( :, :, IPHASE ), CVNORMX_ALL ) )
                DIFF_STAND_DIVDX_ALL( IPHASE ) = COEF / HDC
            END DO

            Conditional_MAT_DISOPT_ELE2: IF ( between_elements ) THEN
                DTDX_GI2_ALL = 0.0 ; DTOLDDX_GI2_ALL = 0.0
                DO CV_SKLOC=1,CV_SNLOC
                    CV_KLOC=CV_SLOC2LOC( CV_SKLOC )
                    CV_KLOC2 = CV_OTHER_LOC( CV_KLOC )
                    DTDX_GI2_ALL = DTDX_GI2_ALL + SCVFEN( CV_KLOC, GI ) *  LOC2_DTX_ELE_ALL( :, :, CV_KLOC )
                    DTOLDDX_GI2_ALL = DTOLDDX_GI2_ALL + SCVFEN( CV_KLOC, GI ) * LOC2_DTOLDX_ELE_ALL( :, :, CV_KLOC )
                END DO

                DIFF_GI2 = 0.0
                DO MAT_KLOC = 1, MAT_NLOC
                    MAT_KLOC2 = MAT_OTHER_LOC( MAT_KLOC )
                    IF ( MAT_KLOC2 /= 0 ) THEN
                        MAT_NODK2 = MAT_NDGLN( ( ELE2 - 1 ) * MAT_NLOC + MAT_KLOC2 )
                        DO IPHASE = 1, NPHASE
                            DIFF_GI2( :, :, IPHASE ) = DIFF_GI2( :, :, IPHASE ) &
                                + SMATFEN( MAT_KLOC, GI ) * TDIFFUSION( MAT_NODK2, :, :, IPHASE )
                        END DO
                    END IF
                END DO

                DO IPHASE = 1, NPHASE
                    N_DOT_DKDT2_ALL( IPHASE ) = DOT_PRODUCT( CVNORMX_ALL, MATMUL( DIFF_GI2( :, :, IPHASE ), DTDX_GI2_ALL( :, IPHASE ) ) )
                    N_DOT_DKDTOLD2_ALL( IPHASE ) = DOT_PRODUCT( CVNORMX_ALL, MATMUL( DIFF_GI2( :, :, IPHASE ), DTOLDDX_GI2_ALL( :, IPHASE ) ) )

                    COEF = DOT_PRODUCT( CVNORMX_ALL, MATMUL( DIFF_GI2( :, :, IPHASE ), CVNORMX_ALL ) )
                    DIFF_STAND_DIVDX2_ALL( IPHASE ) = COEF  /HDC
                END DO

                N_DOT_DKDT_ALL = 0.5 * ( N_DOT_DKDT_ALL + N_DOT_DKDT2_ALL )
                N_DOT_DKDTOLD_ALL = 0.5 * ( N_DOT_DKDTOLD_ALL + N_DOT_DKDTOLD2_ALL )

                DIFF_STAND_DIVDX_ALL = MIN( DIFF_STAND_DIVDX_ALL, DIFF_STAND_DIVDX2_ALL )

            END IF Conditional_MAT_DISOPT_ELE2


            DIFF_COEF_DIVDX = MAX( DIFF_MIN_FRAC * DIFF_STAND_DIVDX_ALL, N_DOT_DKDT_ALL / TOLFUN_MANY( T_CV_NODJ - T_CV_NODI ) )
            DIFF_COEFOLD_DIVDX = MAX( DIFF_MIN_FRAC * DIFF_STAND_DIVDX_ALL, N_DOT_DKDTOLD_ALL / TOLFUN_MANY( TOLD_CV_NODJ - TOLD_CV_NODI ) )

            DIFF_COEF_DIVDX = MIN( DIFF_MAX_FRAC * DIFF_STAND_DIVDX_ALL, DIFF_COEF_DIVDX )
            DIFF_COEFOLD_DIVDX = MIN( DIFF_MAX_FRAC * DIFF_STAND_DIVDX_ALL, DIFF_COEFOLD_DIVDX )

        END IF Cond_ZerDiff

        !    IF ( SELE /= 0 ) THEN
        IF ( on_domain_boundary ) THEN
            DO IPHASE=1,NPHASE
                IF( LOC_WIC_T_BC( IPHASE ) /= WIC_T_BC_DIRICHLET ) THEN
                    DIFF_COEF_DIVDX( IPHASE ) = 0.0
                    DIFF_COEFOLD_DIVDX( IPHASE ) = 0.0
                ENDIF
            END DO
        ENDIF



        RETURN

    END SUBROUTINE DIFFUS_CAL_COEFF


    !> This sub calculates the effective diffusion coefficientd STRESS_IJ_ELE_EXT
    !> it only works for between element contributions.
    !> based on a high order scheme.
    !> The matrix  S_INV_NNX_MAT12 is used to calculate the rows of the matrix with STRESS_IJ_ELE_EXT.
    !> This implements the stress and tensor form of diffusion and calculates a jump conidition.
    !> which is in DIFF_COEF_DIVDX, DIFF_COEFOLD_DIVDX
    !> The coefficient are in N_DOT_DKDU, N_DOT_DKDUOLD.
    !> look at the manual DG treatment of viscocity.
    SUBROUTINE LINEAR_HIGH_DIFFUS_CAL_COEFF_STRESS_OR_TENSOR( STRESS_IJ_ELE_EXT,  S_INV_NNX_MAT12,  &
        STRESS_FORM, STRESS_FORM_STAB, ZERO_OR_TWO_THIRDS, &
        U_SNLOC, U_NLOC, CV_SNLOC, NPHASE,  &
        SBUFEN_REVERSED,SBCVFEN_REVERSED, SDETWEI, SBCVNGI, NDIM, SLOC_UDIFFUSION, SLOC_UDIFFUSION_VOL, SLOC2_UDIFFUSION, SLOC2_UDIFFUSION_VOL, DIFF_GI_ADDED, &
        ON_BOUNDARY, SNORMXN_ALL  )
        IMPLICIT NONE
        LOGICAL, intent( in ) :: STRESS_FORM, STRESS_FORM_STAB, ON_BOUNDARY
        INTEGER, intent( in ) :: U_SNLOC, U_NLOC, CV_SNLOC, NPHASE,  &
            &                   SBCVNGI, NDIM
        REAL, intent( in ) :: ZERO_OR_TWO_THIRDS
        REAL, DIMENSION( NDIM, NDIM, NPHASE, U_SNLOC, 2*U_NLOC ), intent( inout ) :: STRESS_IJ_ELE_EXT
        REAL, DIMENSION( NDIM, U_SNLOC, 2*U_NLOC ), intent( inout ) :: S_INV_NNX_MAT12
        REAL, DIMENSION( SBCVNGI, CV_SNLOC ), intent( in ) :: SBCVFEN_REVERSED
        REAL, DIMENSION( SBCVNGI, U_SNLOC  ), intent( in ) :: SBUFEN_REVERSED
        REAL, DIMENSION( SBCVNGI ), intent( in ) :: SDETWEI
        REAL, DIMENSION( NDIM,NDIM,NPHASE,CV_SNLOC ), intent( in ) :: SLOC_UDIFFUSION, SLOC2_UDIFFUSION
        REAL, DIMENSION( NPHASE,CV_SNLOC ), intent( in ) :: SLOC_UDIFFUSION_VOL, SLOC2_UDIFFUSION_VOL
        ! DIFF_GI_ADDED( IDIM, :,:) is for dimension IDIM e.g IDIM=1 corresponds to U
        ! the rest is for the diffusion tensor.
        REAL, DIMENSION( NDIM, NDIM,NDIM, NPHASE, SBCVNGI), intent( in ) :: DIFF_GI_ADDED
        REAL, DIMENSION( NDIM, SBCVNGI ), intent( in ) :: SNORMXN_ALL
        ! local variables...
        ! If FAST then use the fast version that is less well tested..
        LOGICAL, PARAMETER :: FAST = .true.

        REAL, DIMENSION(NDIM,NDIM,NPHASE,SBCVNGI) :: DIFF_GI, DIFF_GI2
        REAL, DIMENSION(NPHASE,SBCVNGI) :: DIFF_VOL_GI, DIFF_VOL_GI2
        ! for rapid version of code...
        REAL, DIMENSION(NDIM,NDIM,NPHASE,U_SNLOC,U_SNLOC) :: MAT_SUFXX
        REAL, DIMENSION(NDIM,NPHASE,U_SNLOC,U_SNLOC) :: MAT_SUFVOL

        !    REAL, DIMENSION(NDIM,Ndim) :: two_dim
        !    REAL, DIMENSION(NDIM) :: one_dim

        INTEGER :: IDIM,JDIM,CV_SKLOC
        INTEGER :: SGI,IPHASE,U_JLOC12,I,U_SILOC,U_SJLOC
        REAL :: RDUM


        !          ALLOCATE( DIFF_GI(NDIM,NDIM,NPHASE,SBCVNGI) )
        !          ALLOCATE( DIFF_GI2(NDIM,NDIM,NPHASE,SBCVNGI) )

        !          ALLOCATE( DIFF_VOL_GI(NPHASE,SBCVNGI) )
        !          ALLOCATE( DIFF_VOL_GI2(NPHASE,SBCVNGI) )

        DIFF_GI = 0.0
        DIFF_VOL_GI = 0.0
        DO CV_SKLOC = 1, CV_SNLOC
            DO SGI=1,SBCVNGI
                DO IPHASE=1, NPHASE
                    DIFF_GI( 1:NDIM , 1:NDIM, IPHASE, SGI ) = DIFF_GI( 1:NDIM , 1:NDIM, IPHASE, SGI ) &
                        + SBCVFEN_REVERSED(SGI,CV_SKLOC) * SLOC_UDIFFUSION( 1:NDIM , 1:NDIM , IPHASE, CV_SKLOC )

                    DIFF_VOL_GI( IPHASE, SGI ) = DIFF_VOL_GI( IPHASE, SGI ) &
                        + SBCVFEN_REVERSED(SGI,CV_SKLOC) * SLOC_UDIFFUSION_VOL( IPHASE, CV_SKLOC )
                END DO
            END DO
        END DO
        DIFF_GI=MAX(0.0, DIFF_GI)
        DIFF_VOL_GI=MAX(0.0, DIFF_VOL_GI)

        IF(.NOT.ON_BOUNDARY) THEN
            ! neighbouring element...
            DIFF_GI2 = 0.0
            DIFF_VOL_GI2 = 0.0
            DO CV_SKLOC = 1, CV_SNLOC
                DO SGI=1,SBCVNGI
                    DO IPHASE=1, NPHASE
                        DIFF_GI2( 1:NDIM, 1:NDIM, IPHASE, SGI )= DIFF_GI2( 1:NDIM, 1:NDIM, IPHASE, SGI ) +SBCVFEN_REVERSED(SGI,CV_SKLOC) &
                            *SLOC2_UDIFFUSION(1:NDIM, 1:NDIM ,IPHASE, CV_SKLOC)

                        DIFF_VOL_GI2( IPHASE, SGI )= DIFF_VOL_GI2( IPHASE, SGI ) +SBCVFEN_REVERSED(SGI,CV_SKLOC) &
                            *SLOC2_UDIFFUSION_VOL(IPHASE, CV_SKLOC)
                    END DO
                END DO
            END DO
            DIFF_GI2=MAX(0.0, DIFF_GI2)
            DIFF_VOL_GI2=MAX(0.0, DIFF_VOL_GI2)

            DIFF_GI=0.5*(DIFF_GI+DIFF_GI2)
            DIFF_VOL_GI=0.5*(DIFF_VOL_GI+DIFF_VOL_GI2)
        ENDIF


        IF(STRESS_FORM_STAB) THEN

            DO JDIM=1,NDIM
                DO IDIM=1,NDIM
                    DIFF_GI(IDIM, JDIM, :, :) = DIFF_GI(IDIM, JDIM, :, :) &
                        + SQRT( DIFF_GI_ADDED(IDIM, 1,1, :, :) * DIFF_GI_ADDED(JDIM, 1,1, :, :) )

                END DO
            END DO

        ELSE
            DO IDIM=1,NDIM
                DIFF_GI(IDIM, IDIM, :, :) = DIFF_GI(IDIM, IDIM, :, :) &
                    +  DIFF_GI_ADDED(IDIM, 1,1, :, :)
            END DO
        ENDIF



        STRESS_IJ_ELE_EXT=0.0


        IF(STRESS_FORM) THEN
            IF(FAST) THEN ! The rapid version
                MAT_SUFXX=0.0
                MAT_SUFVOL=0.0

                DO U_SILOC=1,U_SNLOC
                    DO U_SJLOC=1,U_SNLOC
                        DO SGI=1,SBCVNGI
                            DO JDIM=1,NDIM
                                RDUM = SNORMXN_ALL(JDIM,SGI)*SBUFEN_REVERSED(SGI,U_SILOC)*SBUFEN_REVERSED(SGI,U_SJLOC)*SDETWEI( SGI )
                                DO IPHASE=1,NPHASE
                                    DO IDIM=1,NDIM
                                        ! take -ve as its a surface integral...
                                        MAT_SUFXX(IDIM,JDIM,IPHASE,U_SILOC,U_SJLOC) = MAT_SUFXX(IDIM,JDIM,IPHASE,U_SILOC,U_SJLOC) &
                                            -  RDUM*DIFF_GI( IDIM, JDIM, IPHASE, SGI )
                                    END DO
                                    MAT_SUFVOL(JDIM,IPHASE,U_SILOC,U_SJLOC) = MAT_SUFVOL(JDIM,IPHASE,U_SILOC,U_SJLOC) &
                                        -  RDUM*DIFF_VOL_GI( IPHASE, SGI )
                                END DO
                            END DO
                        END DO
                    END DO
                END DO



                DO I=1,U_SNLOC
                    DO U_JLOC12=1,U_NLOC*2
                        DO U_SILOC=1,U_SNLOC
                            DO IPHASE=1,NPHASE
                                CALL CALC_STRESS_TEN_REDUCE(STRESS_IJ_ELE_EXT( :, :, IPHASE, U_SILOC, U_JLOC12 ), ZERO_OR_TWO_THIRDS, NDIM,    &
                                    MAT_SUFXX(:,:,IPHASE,U_SILOC,I), MAT_SUFVOL(:,IPHASE,U_SILOC,I),  S_INV_NNX_MAT12( :, I, U_JLOC12 )  )

                            END DO
                        END DO

                    END DO

                END DO
            ELSE ! less rapid version...
                DO U_JLOC12=1,U_NLOC*2
                    DO U_SILOC=1,U_SNLOC
                        DO I=1,U_SNLOC
                            DO SGI=1,SBCVNGI
                                DO IPHASE=1,NPHASE
                                    ! take -ve as its a surface integral...
                                    CALL CALC_STRESS_TEN( STRESS_IJ_ELE_EXT( :, :, IPHASE, U_SILOC, U_JLOC12 ), ZERO_OR_TWO_THIRDS, NDIM, &
                                        - SNORMXN_ALL(:,SGI)*SBUFEN_REVERSED(SGI,U_SILOC)* SBUFEN_REVERSED(SGI,I)*SDETWEI( SGI ), S_INV_NNX_MAT12( 1:NDIM, I, U_JLOC12 ), DIFF_GI( :, :, IPHASE, SGI ), DIFF_VOL_GI( IPHASE, SGI) )
                                END DO
                            END DO
                        END DO

                    END DO
                END DO
            ENDIF

        ELSE ! tensor form of viscocity...
            IF(FAST) THEN ! The rapid version

                MAT_SUFXX=0.0

                DO U_SILOC=1,U_SNLOC
                    DO U_SJLOC=1,U_SNLOC
                        DO SGI=1,SBCVNGI
                            DO IDIM=1,NDIM
                                RDUM = SNORMXN_ALL(IDIM,SGI)*SBUFEN_REVERSED(SGI,U_SILOC)*SBUFEN_REVERSED(SGI,U_SJLOC)*SDETWEI( SGI )
                                DO IPHASE=1,NPHASE
                                    DO JDIM=1,NDIM
                                        ! take -ve as its a surface integral...
                                        MAT_SUFXX(IDIM,JDIM,IPHASE,U_SILOC,U_SJLOC) = MAT_SUFXX(IDIM,JDIM,IPHASE,U_SILOC,U_SJLOC) &
                                            -  RDUM*DIFF_GI( IDIM, JDIM, IPHASE, SGI )
                                    END DO
                                END DO
                            END DO
                        END DO
                    END DO
                END DO
                ! STRESS_IJ_ELE_EXT = MAT_SUFX*S_INV_NNX_MAT12
                DO U_JLOC12=1,U_NLOC*2
                    DO U_SILOC=1,U_SNLOC
                        DO I=1,U_SNLOC
                            DO IPHASE=1,NPHASE
                                DO IDIM=1,NDIM
                                    STRESS_IJ_ELE_EXT( 1,1, IPHASE, U_SILOC, U_JLOC12 ) = STRESS_IJ_ELE_EXT( 1,1, IPHASE, U_SILOC, U_JLOC12 ) &
                                        + SUM(  MAT_SUFXX(IDIM,:,IPHASE, U_SILOC, I) *  S_INV_NNX_MAT12( :, I, U_JLOC12 )  )
                                END DO
                            END DO
                        END DO

                    END DO
                END DO

            ELSE  ! The rapid version

                DO SGI=1,SBCVNGI
                    DO U_JLOC12=1,U_NLOC*2
                        DO U_SILOC=1,U_SNLOC

                            DO I=1,U_SNLOC
                                DO IPHASE=1,NPHASE
                                    DO IDIM=1,NDIM
                                        STRESS_IJ_ELE_EXT( 1,1, IPHASE, U_SILOC, U_JLOC12 ) = STRESS_IJ_ELE_EXT( 1,1, IPHASE, U_SILOC, U_JLOC12 ) &
                                            - SNORMXN_ALL(IDIM,SGI)*SBUFEN_REVERSED(SGI,U_SILOC)* SBUFEN_REVERSED(SGI,I)*SDETWEI( SGI )  &
                                            * SUM( DIFF_GI( IDIM, :, IPHASE, SGI ) *  S_INV_NNX_MAT12( :, I, U_JLOC12 ) )
                                    !                                 * DIFF_GI( IDIM, idim, IPHASE, SGI ) *  S_INV_NNX_MAT12( idim, I, U_JLOC12 )
                                    END DO
                                END DO
                            END DO
                        END DO

                    END DO
                END DO
            ENDIF ! endof if THEN ELSE OF The rapid version
            ! all other components are the same...
            DO IDIM=2,NDIM
                STRESS_IJ_ELE_EXT( IDIM,IDIM, :,:,: ) = STRESS_IJ_ELE_EXT( 1,1, :,:,: )
            END DO

        ENDIF

        !          CALL CALC_STRESS_TEN( STRESS_IJ_ELE( :, :, IPHASE, U_SILOC, U_JLOC_EXT ), ZERO_OR_TWO_THIRDS, NDIM, &
        !               UFENX_ALL( 1:NDIM, U_ILOC, GI ), UFENX_ALL( 1:NDIM, U_JLOC, GI )* DETWEI( GI ), TEN_XX( :, :, IPHASE, GI ), TEN_VOL( IPHASE, GI) )


        RETURN

    END SUBROUTINE LINEAR_HIGH_DIFFUS_CAL_COEFF_STRESS_OR_TENSOR











    !> determine stress form of viscocity...
    SUBROUTINE CALC_STRESS_TEN(STRESS_IJ, ZERO_OR_TWO_THIRDS, NDIM,    &
        UFENX_ILOC, UFENX_JLOC,  TEN_XX, TEN_VOL )
        IMPLICIT NONE
        INTEGER, intent( in )  :: NDIM
        REAL, DIMENSION( :, :  ), intent( inOUT ) :: STRESS_IJ
        REAL, DIMENSION( : ), intent( in ) :: UFENX_ILOC
        REAL, DIMENSION( :,: ), intent( in ) :: TEN_XX
        ! TEN_VOL is volumetric viscocity - mostly set to zero other than q-scheme or use with kinetic theory
        REAL, intent( in ) :: TEN_VOL
        REAL, DIMENSION( : ), intent( in ) :: UFENX_JLOC
        REAL, intent( in ) :: ZERO_OR_TWO_THIRDS
        ! Local variables...
        REAL :: FEN_TEN_XX(NDIM,NDIM),FEN_TEN_VOL(NDIM)
        INTEGER :: IDIM,JDIM


        DO IDIM=1,NDIM
            FEN_TEN_XX(IDIM,:)=UFENX_ILOC(:) * TEN_XX(IDIM,:)
        END DO
        FEN_TEN_VOL(:)=UFENX_ILOC(:) * TEN_VOL

        DO IDIM=1,NDIM
            STRESS_IJ( IDIM,IDIM ) = STRESS_IJ( IDIM,IDIM ) + SUM( FEN_TEN_XX(IDIM,:) * UFENX_JLOC(:) )
        END DO

        DO JDIM=1,NDIM
            DO IDIM=1,NDIM
                !               STRESS_IJ( IDIM,JDIM ) = STRESS_IJ( IDIM,JDIM ) + FEN_TEN_XX(IDIM,JDIM) * UFENX_JLOC(JDIM)
                STRESS_IJ( IDIM,JDIM ) = STRESS_IJ( IDIM,JDIM ) + FEN_TEN_XX(IDIM,JDIM) * UFENX_JLOC(IDIM)
            END DO
        END DO

        DO JDIM=1,NDIM
            DO IDIM=1,NDIM
                STRESS_IJ( IDIM,JDIM ) = STRESS_IJ( IDIM,JDIM ) &
                    - ZERO_OR_TWO_THIRDS * FEN_TEN_XX(IDIM,IDIM) * UFENX_JLOC(JDIM) &
                    + FEN_TEN_VOL(IDIM) * UFENX_JLOC(JDIM)
            END DO
        END DO

        RETURN

    END SUBROUTINE CALC_STRESS_TEN




    !> determine stress form of viscocity...
    SUBROUTINE CALC_STRESS_TEN_REDUCE(STRESS_IJ, ZERO_OR_TWO_THIRDS, NDIM,    &
        FEN_TEN_XX, FEN_TEN_VOL,  UFENX_JLOC  )
        IMPLICIT NONE
        INTEGER, intent( in )  :: NDIM
        REAL, DIMENSION( NDIM, NDIM  ), intent( inOUT ) :: STRESS_IJ
        REAL, DIMENSION( NDIM, NDIM ), intent( in ) :: FEN_TEN_XX
        REAL, DIMENSION( NDIM ), intent( in ) :: FEN_TEN_VOL
        ! TEN_VOL is volumetric viscocity - mostly set to zero other than q-scheme or use with kinetic theory
        REAL, DIMENSION( NDIM ), intent( in ) :: UFENX_JLOC
        REAL, intent( in ) :: ZERO_OR_TWO_THIRDS
        ! Local variables...
        INTEGER :: IDIM,JDIM

        DO IDIM=1,NDIM
            STRESS_IJ( IDIM,IDIM ) = STRESS_IJ( IDIM,IDIM ) + SUM( FEN_TEN_XX(IDIM,:) * UFENX_JLOC(:) )
        END DO

        DO JDIM=1,NDIM
            DO IDIM=1,NDIM
                !               STRESS_IJ( IDIM,JDIM ) = STRESS_IJ( IDIM,JDIM ) + FEN_TEN_XX(IDIM,JDIM) * UFENX_JLOC(JDIM)
                STRESS_IJ( IDIM,JDIM ) = STRESS_IJ( IDIM,JDIM ) + FEN_TEN_XX(IDIM,JDIM) * UFENX_JLOC(IDIM)
            END DO
        END DO

        DO JDIM=1,NDIM
            DO IDIM=1,NDIM
                STRESS_IJ( IDIM,JDIM ) = STRESS_IJ( IDIM,JDIM ) &
                    - ZERO_OR_TWO_THIRDS * FEN_TEN_XX(IDIM,IDIM) * UFENX_JLOC(JDIM) &
                    + FEN_TEN_VOL(IDIM) * UFENX_JLOC(JDIM)
            END DO
        END DO

        RETURN

    END SUBROUTINE CALC_STRESS_TEN_REDUCE




    !> Adjust TMIN to take into account different sized CV's.
    !> if RESET_STORE then reset TMIN to orginal values.
    SUBROUTINE CAL_LIM_VOL_ADJUST( TMIN_STORE, TMIN, T, TMIN_NOD, RESET_STORE, MASS_CV, &
        &                         CV_NODI_IPHA, CV_NODJ_IPHA, IPHASE, CV_NONODS, INCOME )
        implicit none
        REAL, intent( in ) :: INCOME
        INTEGER, intent( in ) :: CV_NODI_IPHA, CV_NODJ_IPHA,IPHASE, CV_NONODS
        LOGICAL, intent( in ) :: RESET_STORE
        REAL, intent( inout ) :: TMIN_STORE
        REAL, DIMENSION( : ), intent( inout ) :: TMIN
        REAL, DIMENSION( : ), intent( in ) :: T
        INTEGER, DIMENSION( : ), intent( in ) :: TMIN_NOD
        REAL, DIMENSION( : ), intent( in ) :: MASS_CV
        ! Local variables...
        REAL DX1, DX2_MIN, COEFF
        INTEGER CV_NODI, CV_NODJ
        LOGICAL, PARAMETER :: DEF_BOUNDED = .FALSE.

        CV_NODI = CV_NODI_IPHA-(IPHASE-1)*CV_NONODS
        CV_NODJ = CV_NODJ_IPHA-(IPHASE-1)*CV_NONODS

        IF ( RESET_STORE ) THEN

            IF ( INCOME < 0.5 ) THEN
                TMIN( CV_NODI_IPHA ) = TMIN_STORE
            ELSE
                TMIN( CV_NODJ_IPHA ) = TMIN_STORE
            ENDIF

        ELSE

            DX1 = 0.5 * ( MASS_CV(CV_NODI) + MASS_CV(CV_NODJ) )

            IF ( INCOME < 0.5 ) THEN
                DX2_MIN = 0.5 * ( MASS_CV( TMIN_NOD(CV_NODI_IPHA)-(IPHASE-1)*CV_NONODS) &
                    + MASS_CV( CV_NODI) )
                TMIN_STORE = TMIN(CV_NODI_IPHA)
                IF ( DEF_BOUNDED ) THEN ! This produces strictly bounded always soln
                    COEFF = MIN( 1.0, (DX1/DX2_MIN) )
                ELSE
                    COEFF = (DX1/DX2_MIN)
                ENDIF
                TMIN( CV_NODI_IPHA ) = T(CV_NODI_IPHA) + COEFF * ( TMIN_STORE - T(CV_NODI_IPHA) )
            ELSE
                DX2_MIN = 0.5 * ( MASS_CV( TMIN_NOD(CV_NODJ_IPHA)-(IPHASE-1)*CV_NONODS) &
                    + MASS_CV( CV_NODJ))
                TMIN_STORE = TMIN(CV_NODJ_IPHA)
                IF ( DEF_BOUNDED ) THEN ! This produces strictly bounded always soln
                    COEFF = MIN( 1.0, (DX1/DX2_MIN) )
                ELSE
                    COEFF = (DX1/DX2_MIN)
                END IF
                TMIN(CV_NODJ_IPHA) = T(CV_NODJ_IPHA) + COEFF * ( TMIN_STORE - T(CV_NODJ_IPHA) )
            END IF

        END IF

        RETURN
    END SUBROUTINE CAL_LIM_VOL_ADJUST

    !> Form approximate surface normal (NORMX_ALL(1),NORMX_ALL(2),NORMX_ALL(3))
    SUBROUTINE DGSIMPLNORM_ALL( NLOC, SNLOC, NDIM,  &
        XL_ALL, XSL_ALL, NORMX_ALL )
        IMPLICIT NONE
        INTEGER, intent( in ) :: NLOC, SNLOC, NDIM
        REAL, DIMENSION( NDIM, NLOC ), intent( in ) :: XL_ALL
        REAL, DIMENSION( NDIM, SNLOC ), intent( in ) :: XSL_ALL
        REAL, DIMENSION( NDIM ), intent( inout ) :: NORMX_ALL
        ! Local variables
        REAL :: XC(NDIM), SXC(NDIM), NORM
        INTEGER :: IDIM

        DO IDIM = 1, NDIM
            XC(IDIM) = SUM( XL_ALL( IDIM, : ) )

            SXC(IDIM) = SUM( XSL_ALL( IDIM, : ) )
        END DO

        NORMX_ALL = SXC / REAL( SNLOC )  - XC /  REAL( NLOC )

        NORM = SQRT( SUM( NORMX_ALL**2 ) )

        NORMX_ALL = NORMX_ALL / NORM

        RETURN

    END SUBROUTINE DGSIMPLNORM_ALL



    !> Form approximate surface normal (NORMX,NORMY,NORMZ)
    SUBROUTINE DGSIMPLNORM( ELE, SILOC2ILOC, NLOC, SNLOC, XONDGL, &
        X, Y, Z, NORMX, NORMY, NORMZ )
        !sprint_to_do where this is being called use the new one with the new memory
        !and then remove
        IMPLICIT NONE
        INTEGER, intent( in ) :: ELE, NLOC, SNLOC
        INTEGER, DIMENSION( : ), intent( in ) ::  SILOC2ILOC
        INTEGER, DIMENSION( : ), intent( in ) :: XONDGL
        REAL, DIMENSION( : ), intent( in ) :: X, Y, Z
        REAL, intent( inout ) :: NORMX, NORMY, NORMZ
        ! Local variables
        REAL :: XC, YC, ZC, SXC, SYC, SZC, NORM
        INTEGER :: XNODI, ILOC, SILOC

        XC = 0.0
        YC = 0.0
        ZC = 0.0
        DO ILOC = 1, NLOC
            XNODI = XONDGL(( ELE - 1 ) * NLOC + ILOC )
            XC = XC + X( XNODI ) / REAL( NLOC )
            YC = YC + Y( XNODI ) / REAL( NLOC )
            ZC = ZC + Z( XNODI ) / REAL( NLOC )
        END DO

        SXC = 0.0
        SYC = 0.0
        SZC = 0.0
        DO SILOC = 1, SNLOC
            ILOC = SILOC2ILOC( SILOC )
            XNODI = XONDGL(( ELE - 1 ) * NLOC+ ILOC )
            SXC = SXC + X( XNODI ) / REAL( SNLOC )
            SYC = SYC + Y( XNODI ) / REAL( SNLOC )
            SZC = SZC + Z( XNODI ) / REAL( SNLOC )
        END DO
        NORMX = SXC - XC
        NORMY = SYC - YC
        NORMZ = SZC - ZC

        NORM = SQRT( NORMX**2 + NORMY**2 + NORMZ**2 )

        NORMX = NORMX / NORM
        NORMY = NORMY / NORM
        NORMZ = NORMZ / NORM

        RETURN

    END SUBROUTINE DGSIMPLNORM


    !sprint_to_do! do we need two? this one seems a simpler version of the other one, is the speedup worth it?
    !> Computes the limited values at the interface, not as generic as the anisotropic one and never used actually...
    SUBROUTINE ISOTROPIC_LIMITER_ALL( &
        ! FOR SUB SURRO_CV_MINMAX:
        T_ALL, TOLD_ALL, T2_ALL, T2OLD_ALL, DEN_ALL, DENOLD_ALL, IGOT_T2, NPHASE, CV_NONODS, nsmall_colm, SMALL_CENTRM, SMALL_FINDRM, SMALL_COLM, &
        STOTEL, CV_SNLOC, CV_SNDGLN, SUF_T_BC_ALL, SUF_T2_BC_ALL, SUF_D_BC_ALL, WIC_T_BC_ALL, WIC_T2_BC_ALL, WIC_D_BC_ALL, &
        MASS_CV, &
        ! FOR SUB CALC_LIMIT_MATRIX_MAX_MIN:
        TOLDUPWIND_MAT_ALL, DENOLDUPWIND_MAT_ALL, T2OLDUPWIND_MAT_ALL, &
        TUPWIND_MAT_ALL, DENUPWIND_MAT_ALL, T2UPWIND_MAT_ALL )
        INTEGER, intent( in ) :: IGOT_T2, NPHASE, CV_NONODS, nsmall_colm, STOTEL, CV_SNLOC
        REAL, DIMENSION( :, : ), intent( in ) :: T_ALL, TOLD_ALL, T2_ALL, T2OLD_ALL, DEN_ALL, DENOLD_ALL
        REAL, DIMENSION( : ), intent( in ) :: MASS_CV
        REAL, DIMENSION( :, : ), intent( inout ) :: TOLDUPWIND_MAT_ALL, DENOLDUPWIND_MAT_ALL, T2OLDUPWIND_MAT_ALL, &
            TUPWIND_MAT_ALL,    DENUPWIND_MAT_ALL,    T2UPWIND_MAT_ALL
        INTEGER, DIMENSION( : ), intent( in ) :: SMALL_CENTRM, SMALL_FINDRM
        INTEGER, DIMENSION( : ), intent( in ) :: SMALL_COLM
        INTEGER, DIMENSION( : ), intent( in ) :: CV_SNDGLN
        REAL, DIMENSION( :, :, : ), intent( in ), pointer :: SUF_T_BC_ALL, SUF_T2_BC_ALL, SUF_D_BC_ALL
        INTEGER, DIMENSION( :,:, : ), intent( in ) :: WIC_T_BC_ALL, WIC_T2_BC_ALL, WIC_D_BC_ALL

        ! Local variables...
        real, dimension(NPHASE, CV_NONODS) :: TMIN_ALL, TMAX_ALL, TOLDMIN_ALL, TOLDMAX_ALL, DENMIN_ALL, DENMAX_ALL, DENOLDMIN_ALL, DENOLDMAX_ALL
        integer, dimension(NPHASE, CV_NONODS) :: TMIN_NOD_ALL, TMAX_NOD_ALL, TOLDMIN_NOD_ALL, TOLDMAX_NOD_ALL, DENMIN_NOD_ALL, DENMAX_NOD_ALL, &
                                DENOLDMIN_NOD_ALL, DENOLDMAX_NOD_ALL

        real, dimension(NPHASE*igot_t2, CV_NONODS*igot_t2) :: T2MIN_ALL, T2MAX_ALL, T2OLDMIN_ALL, T2OLDMAX_ALL
        integer, dimension(nphase*igot_t2, cv_nonods*igot_t2) :: T2MIN_NOD_ALL, T2MAX_NOD_ALL, T2OLDMIN_NOD_ALL, T2OLDMAX_NOD_ALL

        INTEGER :: CV_NODI, IMID, IPHASE

        ! For each node, find the largest and smallest value of T and
        ! DENSITY for both the current and previous timestep, out of
        ! the node value and all its surrounding nodes including Dirichlet b.c's.
        CALL SURRO_CV_MINMAX( TMAX_ALL, TMIN_ALL, TOLDMAX_ALL, TOLDMIN_ALL, DENMAX_ALL, DENMIN_ALL, DENOLDMAX_ALL, DENOLDMIN_ALL, &
            T2MAX_ALL, T2MIN_ALL, T2OLDMAX_ALL, T2OLDMIN_ALL, &
            T_ALL, TOLD_ALL, T2_ALL, T2OLD_ALL, DEN_ALL, DENOLD_ALL, IGOT_T2, NPHASE, CV_NONODS, SMALL_FINDRM, SMALL_COLM, &
            STOTEL, CV_SNLOC, CV_SNDGLN, SUF_T_BC_ALL, SUF_T2_BC_ALL, SUF_D_BC_ALL, WIC_T_BC_ALL, WIC_T2_BC_ALL, WIC_D_BC_ALL, &
            TMIN_NOD_ALL, TMAX_NOD_ALL, TOLDMIN_NOD_ALL, TOLDMAX_NOD_ALL, &
            T2MIN_NOD_ALL, T2MAX_NOD_ALL, T2OLDMIN_NOD_ALL, T2OLDMAX_NOD_ALL, &
            DENMIN_NOD_ALL, DENMAX_NOD_ALL, DENOLDMIN_NOD_ALL, DENOLDMAX_NOD_ALL )

        ! Populate  limiting matrix based on max and min values OLD:
        CALL CALC_LIMIT_MATRIX_MAX_MIN(TOLDMAX_ALL, TOLDMIN_ALL, DENOLDMAX_ALL, DENOLDMIN_ALL, &
            T2OLDMAX_ALL, T2OLDMIN_ALL,  &
            TOLD_ALL,  T2OLD_ALL, DENOLD_ALL, IGOT_T2, NPHASE, CV_NONODS, &
            TOLDMIN_NOD_ALL, TOLDMAX_NOD_ALL,  &
            T2OLDMIN_NOD_ALL, T2OLDMAX_NOD_ALL,  &
            DENOLDMIN_NOD_ALL, DENOLDMAX_NOD_ALL,  &
            NSMALL_COLM, SMALL_FINDRM, SMALL_COLM,   &
            TOLDUPWIND_MAT_ALL, DENOLDUPWIND_MAT_ALL, T2OLDUPWIND_MAT_ALL, MASS_CV )

        ! Populate  limiting matrix based on max and min values
        CALL CALC_LIMIT_MATRIX_MAX_MIN(TMAX_ALL, TMIN_ALL, DENMAX_ALL, DENMIN_ALL, &
            T2MAX_ALL, T2MIN_ALL,  &
            T_ALL,  T2_ALL, DEN_ALL, IGOT_T2, NPHASE, CV_NONODS, &
            TMIN_NOD_ALL, TMAX_NOD_ALL,  &
            T2MIN_NOD_ALL, T2MAX_NOD_ALL,  &
            DENMIN_NOD_ALL, DENMAX_NOD_ALL,  &
            NSMALL_COLM, SMALL_FINDRM, SMALL_COLM,   &
            TUPWIND_MAT_ALL, DENUPWIND_MAT_ALL, T2UPWIND_MAT_ALL, MASS_CV )

        ! make sure the diagonal is equal to the value:
        DO CV_NODI=1,CV_NONODS
            IMID=SMALL_CENTRM(CV_NODI)
            DO IPHASE=1,NPHASE
                TUPWIND_MAT_ALL( IPHASE, IMID)=T_ALL( IPHASE, CV_NODI)
                TOLDUPWIND_MAT_ALL(  IPHASE, IMID)=TOLD_ALL( IPHASE, CV_NODI)

                DENUPWIND_MAT_ALL(  IPHASE, IMID)=DEN_ALL( IPHASE, CV_NODI)
                DENOLDUPWIND_MAT_ALL(  IPHASE, IMID)=DENOLD_ALL( IPHASE, CV_NODI)

                IF( IGOT_T2 == 1 ) THEN
                    T2UPWIND_MAT_ALL(IPHASE, IMID)=T2_ALL( IPHASE, CV_NODI)
                    T2OLDUPWIND_MAT_ALL(IPHASE, IMID)=T2OLD_ALL( IPHASE, CV_NODI)
                ENDIF
            END DO
        END DO

        contains
            !> For each node, find the largest and smallest value of T and
            !> DENSITY for both the current and previous timestep, out of
            !> the node value and all its surrounding nodes including Dirichlet b.c's.
            SUBROUTINE SURRO_CV_MINMAX( TMAX_ALL, TMIN_ALL, TOLDMAX_ALL, TOLDMIN_ALL, DENMAX_ALL, DENMIN_ALL, DENOLDMAX_ALL, DENOLDMIN_ALL, &
                T2MAX_ALL, T2MIN_ALL, T2OLDMAX_ALL, T2OLDMIN_ALL, &
                T_ALL, TOLD_ALL,  T2_ALL, T2OLD_ALL, DEN_ALL, DENOLD_ALL, IGOT_T2, NPHASE, CV_NONODS, FINACV, COLACV, &
                STOTEL, CV_SNLOC, CV_SNDGLN, SUF_T_BC_ALL,  SUF_T2_BC_ALL, SUF_D_BC_ALL, WIC_T_BC_ALL, WIC_T2_BC_ALL, WIC_D_BC_ALL, &
                TMIN_NOD_ALL, TMAX_NOD_ALL, TOLDMIN_NOD_ALL, TOLDMAX_NOD_ALL, &
                T2MIN_NOD_ALL, T2MAX_NOD_ALL, T2OLDMIN_NOD_ALL, T2OLDMAX_NOD_ALL, &
                DENMIN_NOD_ALL, DENMAX_NOD_ALL, DENOLDMIN_NOD_ALL, DENOLDMAX_NOD_ALL )
                IMPLICIT NONE
                INTEGER, intent( in ) :: NPHASE,CV_NONODS, STOTEL,CV_SNLOC, &
                    IGOT_T2
                INTEGER, DIMENSION( : ), intent( in ) :: CV_SNDGLN
                REAL, DIMENSION( :, :, : ), intent( in ) :: SUF_T_BC_ALL, SUF_D_BC_ALL
                REAL, DIMENSION( :, :, : ), intent( in ), pointer :: SUF_T2_BC_ALL
                INTEGER, DIMENSION( : , : , : ), intent( in ) :: WIC_T_BC_ALL, WIC_D_BC_ALL
                INTEGER, DIMENSION( : , : , : ), intent( in ) :: WIC_T2_BC_ALL
                INTEGER, DIMENSION( : ), intent( in ) :: FINACV
                INTEGER, DIMENSION( : ), intent( in ), target :: COLACV
                REAL, DIMENSION( :, : ), intent( inout ) :: TMAX_ALL, TMIN_ALL, TOLDMAX_ALL, TOLDMIN_ALL,  &
                    DENMAX_ALL, DENMIN_ALL, DENOLDMAX_ALL, DENOLDMIN_ALL
                REAL, DIMENSION( :, : ), intent( inout ) :: T2MAX_ALL, T2MIN_ALL, T2OLDMAX_ALL, T2OLDMIN_ALL

                REAL, DIMENSION( :, : ), intent( in ) :: T_ALL,TOLD_ALL,DEN_ALL,DENOLD_ALL
                REAL, DIMENSION( :, : ), intent( in ) :: T2_ALL,T2OLD_ALL
                INTEGER, DIMENSION( :, : ), intent( inout ) :: TMIN_NOD_ALL, TMAX_NOD_ALL, TOLDMIN_NOD_ALL, &
                    TOLDMAX_NOD_ALL, DENMIN_NOD_ALL, DENMAX_NOD_ALL, DENOLDMIN_NOD_ALL, DENOLDMAX_NOD_ALL
                INTEGER, DIMENSION( :, : ), intent( inout ) :: T2MIN_NOD_ALL, T2MAX_NOD_ALL, T2OLDMIN_NOD_ALL, &
                    T2OLDMAX_NOD_ALL
                ! Local variables
                INTEGER :: CV_NODI, IPHASE, CV_SILOC, SELE, CV_INOD
                integer, dimension(:), pointer :: cv_neigh_ptr

                Loop_CV_NODI: DO CV_NODI = 1, CV_NONODS

                    cv_neigh_ptr=>colacv(finacv(cv_nodi):finacv(cv_nodi+1)-1)

                    DO IPHASE = 1, NPHASE
                        TMAX_ALL( IPHASE, CV_NODI ) = maxval(T_ALL( IPHASE, cv_neigh_ptr ))
                        TMAX_NOD_ALL( IPHASE, CV_NODI:CV_NODI ) = cv_neigh_ptr(maxloc(T_ALL( IPHASE, cv_neigh_ptr )))  ! COLN OF THE MAXIMUM VALUE
                        TMIN_ALL( IPHASE, CV_NODI ) = minval(T_ALL( IPHASE, cv_neigh_ptr ))
                        TMIN_NOD_ALL( IPHASE, CV_NODI:CV_NODI ) = cv_neigh_ptr(minloc(T_ALL( IPHASE, cv_neigh_ptr )))
                        TOLDMAX_ALL( IPHASE, CV_NODI ) = maxval(TOLD_ALL( IPHASE, cv_neigh_ptr ))
                        TOLDMAX_NOD_ALL( IPHASE, CV_NODI:CV_NODI ) = cv_neigh_ptr(maxloc(TOLD_ALL( IPHASE, cv_neigh_ptr )))
                        TOLDMIN_ALL( IPHASE, CV_NODI ) = minval(TOLD_ALL( IPHASE, cv_neigh_ptr ))
                        TOLDMIN_NOD_ALL( IPHASE, CV_NODI:CV_NODI ) = cv_neigh_ptr(minloc(TOLD_ALL( IPHASE, cv_neigh_ptr )))
                        IF(IGOT_T2==1) THEN
                            T2MAX_ALL( IPHASE, CV_NODI ) = maxval(T2_ALL( IPHASE, cv_neigh_ptr ))
                            T2MAX_NOD_ALL( IPHASE, CV_NODI:CV_NODI ) =cv_neigh_ptr(maxloc(T2_ALL( IPHASE, cv_neigh_ptr )))
                            T2MIN_ALL( IPHASE, CV_NODI ) = minval(T2_ALL( IPHASE, cv_neigh_ptr ))
                            T2MIN_NOD_ALL( IPHASE, CV_NODI:CV_NODI ) = cv_neigh_ptr(minloc(T2_ALL( IPHASE, cv_neigh_ptr )))
                            T2OLDMAX_ALL( IPHASE, CV_NODI ) = maxval(T2OLD_ALL( IPHASE, cv_neigh_ptr ))
                            T2OLDMAX_NOD_ALL( IPHASE, CV_NODI:CV_NODI ) = cv_neigh_ptr(maxloc(T2OLD_ALL( IPHASE, cv_neigh_ptr )))
                            T2OLDMIN_ALL( IPHASE, CV_NODI ) = minval(T2OLD_ALL( IPHASE, cv_neigh_ptr ))
                            T2OLDMIN_NOD_ALL( IPHASE, CV_NODI:CV_NODI ) = cv_neigh_ptr(minloc(T2OLD_ALL( IPHASE, cv_neigh_ptr )))
                        ENDIF
                        DENMAX_ALL( IPHASE, CV_NODI ) = maxval(DEN_ALL( IPHASE, cv_neigh_ptr ))
                        DENMAX_NOD_ALL( IPHASE, CV_NODI:CV_NODI ) = cv_neigh_ptr(maxloc(DEN_ALL( IPHASE, cv_neigh_ptr )))
                        DENMIN_ALL( IPHASE, CV_NODI ) = minval(DEN_ALL( IPHASE, cv_neigh_ptr ))
                        DENMIN_NOD_ALL( IPHASE, CV_NODI:CV_NODI ) = cv_neigh_ptr(minloc(DEN_ALL( IPHASE, cv_neigh_ptr )))
                        DENOLDMAX_ALL( IPHASE, CV_NODI ) = maxval(DENOLD_ALL( IPHASE, cv_neigh_ptr ))
                        DENOLDMAX_NOD_ALL( IPHASE, CV_NODI:CV_NODI ) = cv_neigh_ptr(maxloc(DENOLD_ALL( IPHASE, cv_neigh_ptr )))
                        DENOLDMIN_ALL( IPHASE, CV_NODI ) = minval(DENOLD_ALL( IPHASE, cv_neigh_ptr ))
                        DENOLDMIN_NOD_ALL( IPHASE, CV_NODI:CV_NODI ) = cv_neigh_ptr(minloc(DENOLD_ALL( IPHASE, cv_neigh_ptr )))
                    END DO

                END DO Loop_CV_NODI

                ! Take into account the Dirichlet b.c's when working out max and min values.
                Loop_SELE: DO SELE= 1, STOTEL

                    Loop_CV_SILOC: DO CV_SILOC = 1, CV_SNLOC

                        CV_INOD=CV_SNDGLN((SELE-1)*CV_SNLOC+CV_SILOC)
                        !          SUF_CV_SI=(SELE-1)*CV_SNLOC+CV_SILOC

                        DO IPHASE=1,NPHASE
                            !             SUF_CV_SI_IPHA = SUF_CV_SI + STOTEL * CV_SNLOC * ( IPHASE - 1 )
                            !             CV_INOD_IPHA=CV_INOD + CV_NONODS*(IPHASE-1)
                            IF( (WIC_T_BC_ALL(1 ,IPHASE, SELE) == WIC_T_BC_DIRICHLET) &
                                .OR.(WIC_T_BC_ALL(1, IPHASE, SELE) == WIC_T_BC_DIRI_ADV_AND_ROBIN)) THEN
                                IF(SUF_T_BC_ALL( 1, IPHASE, CV_SILOC + CV_SNLOC*(SELE-1) ) > TMAX_ALL( IPHASE, CV_INOD ) ) THEN
                                    TMAX_ALL( IPHASE, CV_INOD ) = SUF_T_BC_ALL( 1,  IPHASE, CV_SILOC+CV_SNLOC*(SELE-1) )
                                    TMAX_NOD_ALL( IPHASE, CV_INOD ) =  CV_INOD
                                ENDIF
                                IF(SUF_T_BC_ALL( 1, IPHASE, CV_SILOC + CV_SNLOC*(SELE-1) ) < TMIN_ALL( IPHASE, CV_INOD ) ) THEN
                                    TMIN_ALL( IPHASE, CV_INOD ) = SUF_T_BC_ALL( 1, IPHASE, CV_SILOC+ CV_SNLOC*(SELE-1) )
                                    TMIN_NOD_ALL( IPHASE, CV_INOD ) =  CV_INOD
                                ENDIF

                                IF(SUF_T_BC_ALL( 1, IPHASE, CV_SILOC+ CV_SNLOC*(SELE-1) ) > TOLDMAX_ALL( IPHASE, CV_INOD ) ) THEN
                                    TOLDMAX_ALL( IPHASE, CV_INOD ) = SUF_T_BC_ALL(1, IPHASE, CV_SILOC + CV_SNLOC*( SELE-1 ) )
                                    TOLDMAX_NOD_ALL( IPHASE, CV_INOD ) =  CV_INOD
                                ENDIF
                                IF(SUF_T_BC_ALL( 1 , IPHASE, CV_SILOC + CV_SNLOC* ( SELE -1 ) ) < TOLDMIN_ALL( IPHASE, CV_INOD ) ) THEN
                                    TOLDMIN_ALL( IPHASE, CV_INOD ) = SUF_T_BC_ALL( 1 , IPHASE, CV_SILOC + CV_SNLOC* ( SELE -1) )
                                    TOLDMIN_NOD_ALL( IPHASE, CV_INOD ) =  CV_INOD
                                ENDIF
                            ENDIF

                            ! T2:
                            IF(IGOT_T2==1) THEN
                                IF( (WIC_T2_BC_ALL(1, IPHASE, SELE) == WIC_T_BC_DIRICHLET) &
                                    .OR.(WIC_T2_BC_ALL(1, IPHASE, SELE) == WIC_T_BC_DIRI_ADV_AND_ROBIN)) THEN
                                    IF(SUF_T2_BC_ALL( 1, IPHASE, CV_SILOC + CV_SNLOC* ( SELE-1 ) ) > T2MAX_ALL( IPHASE, CV_INOD ) ) THEN
                                        T2MAX_ALL( IPHASE, CV_INOD ) = SUF_T2_BC_ALL( 1, IPHASE, CV_SILOC + CV_SNLOC * ( SELE - 1 ) )
                                        T2MAX_NOD_ALL( IPHASE, CV_INOD ) =  CV_INOD
                                    ENDIF
                                    IF(SUF_T2_BC_ALL( 1, IPHASE, CV_SILOC + CV_SNLOC * ( SELE - 1) ) < T2MIN_ALL( IPHASE, CV_INOD ) ) THEN
                                        T2MIN_ALL( IPHASE, CV_INOD ) = SUF_T2_BC_ALL( 1, IPHASE, CV_SILOC + CV_SNLOc * ( SELE - 1 ) )
                                        T2MIN_NOD_ALL( IPHASE, CV_INOD ) =  CV_INOD
                                    ENDIF

                                    IF(SUF_T2_BC_ALL( 1, IPHASE, CV_SILOC + CV_SNLOC* ( SELE - 1 ) ) > T2OLDMAX_ALL( IPHASE, CV_INOD ) ) THEN
                                        T2OLDMAX_ALL( IPHASE, CV_INOD ) = SUF_T2_BC_ALL( 1, IPHASE, CV_SILOC + CV_SNLOC * ( SELE - 1 ) )
                                        T2OLDMAX_NOD_ALL( IPHASE, CV_INOD ) =  CV_INOD
                                    ENDIF
                                    IF(SUF_T2_BC_ALL( 1, IPHASE, CV_SILOC + CV_SNLOC * ( SELE - 1 ) ) < T2OLDMIN_ALL( IPHASE, CV_INOD ) ) THEN
                                        T2OLDMIN_ALL( IPHASE, CV_INOD ) = SUF_T2_BC_ALL( 1, IPHASE, CV_SILOC + CV_SNLOC * ( SELE - 1 ) )
                                        T2OLDMIN_NOD_ALL( IPHASE, CV_INOD ) =  CV_INOD
                                    ENDIF
                                ENDIF
                            ENDIF
                            ! DEN:
                            IF( WIC_D_BC_ALL(1 , IPHASE, SELE) == WIC_D_BC_DIRICHLET ) THEN
                                IF(SUF_D_BC_ALL( 1, IPHASE, CV_SILOC + CV_SNLOC * ( SELE - 1 ) ) > DENMAX_ALL( IPHASE, CV_INOD ) ) THEN
                                    DENMAX_ALL( IPHASE, CV_INOD ) = SUF_D_BC_ALL( 1, IPHASE, CV_SILOC + CV_SNLOC * ( SELE - 1 ) )
                                    DENMAX_NOD_ALL( IPHASE, CV_INOD ) =  CV_INOD
                                ENDIF
                                IF(SUF_D_BC_ALL( 1, IPHASE, CV_SILOC + CV_SNLOc * ( SELE - 1 ) ) < DENMIN_ALL( IPHASE, CV_INOD ) ) THEN
                                    DENMIN_ALL( IPHASE, CV_INOD ) = SUF_D_BC_ALL( 1, IPHASE, CV_SILOC + CV_SNLOC * ( SELE - 1 ) )
                                    DENMIN_NOD_ALL( IPHASE, CV_INOD ) =  CV_INOD
                                ENDIF

                                IF(SUF_D_BC_ALL( 1, IPHASE, CV_SILOC + CV_SNLOC * ( SELE - 1 )  ) > DENOLDMAX_ALL( IPHASE, CV_INOD ) ) THEN
                                    DENOLDMAX_ALL( IPHASE, CV_INOD ) = SUF_D_BC_ALL( 1, IPHASE, CV_SILOC + CV_SNLOC * ( SELE - 1 ) )
                                    DENOLDMAX_NOD_ALL( IPHASE, CV_INOD ) =  CV_INOD
                                ENDIF
                                IF(SUF_D_BC_ALL( 1, IPHASE, CV_SILOC + CV_SNLOC * ( SELE - 1 ) ) < DENOLDMIN_ALL( IPHASE, CV_INOD ) ) THEN
                                    DENOLDMIN_ALL( IPHASE, CV_INOD )= SUF_D_BC_ALL( 1, IPHASE, CV_SILOC + CV_SNLOC * ( SELE - 1 ) )
                                    DENOLDMIN_NOD_ALL( IPHASE, CV_INOD ) =  CV_INOD
                                ENDIF
                            ENDIF
                        END DO

                    END DO Loop_CV_SILOC

                END DO Loop_SELE

                RETURN
            END SUBROUTINE SURRO_CV_MINMAX


            !> Populate  limiting matrix based on max and min values
            !> For each node, find the largest and smallest value of T and
            !> DENSITY for both the current and previous timestep, out of
            !> the node value and all its surrounding nodes including Dirichlet b.c's.
            SUBROUTINE CALC_LIMIT_MATRIX_MAX_MIN(TMAX_ALL, TMIN_ALL, DENMAX_ALL, DENMIN_ALL, &
                T2MAX_ALL, T2MIN_ALL, &
                T_ALL,  T2_ALL, DEN_ALL, IGOT_T2, NPHASE, CV_NONODS, &
                TMIN_NOD_ALL, TMAX_NOD_ALL,  &
                T2MIN_NOD_ALL, T2MAX_NOD_ALL, &
                DENMIN_NOD_ALL, DENMAX_NOD_ALL, &
                NSMALL_COLM, SMALL_FINDRM, SMALL_COLM, &
                TUPWIND_MAT_ALL, DENUPWIND_MAT_ALL, T2UPWIND_MAT_ALL, MASS_CV)
                IMPLICIT NONE
                INTEGER, intent( in ) :: NPHASE, CV_NONODS, NSMALL_COLM, IGOT_T2
                INTEGER, DIMENSION( : ), intent( in ) :: SMALL_FINDRM
                INTEGER, DIMENSION( : ), intent( in ) :: SMALL_COLM
                REAL, DIMENSION( :, : ), intent( inout ) :: TMAX_ALL, TMIN_ALL, DENMAX_ALL, DENMIN_ALL
                REAL, DIMENSION( :, : ), intent( inout ) :: T2MAX_ALL, T2MIN_ALL
                REAL, DIMENSION( :, : ), intent( inout ) :: TUPWIND_MAT_ALL, DENUPWIND_MAT_ALL, T2UPWIND_MAT_ALL

                REAL, DIMENSION( :, : ), intent( in ) :: T_ALL, DEN_ALL
                REAL, DIMENSION( :, :), intent( in ) :: T2_ALL
                REAL, DIMENSION( : ), intent( in ) :: MASS_CV
                INTEGER, DIMENSION( :, : ), intent( inout ) :: TMIN_NOD_ALL, TMAX_NOD_ALL, DENMIN_NOD_ALL, DENMAX_NOD_ALL
                INTEGER, DIMENSION( :, : ), intent( inout ) :: T2MIN_NOD_ALL, T2MAX_NOD_ALL
                ! Local variables
                INTEGER :: CV_NODI, CV_NODJ, IPHASE, COUNT
                INTEGER :: COUNT_OUT
                LOGICAL, PARAMETER :: LIM_VOL_ADJUST=.TRUE.
                REAL :: TMIN_STORE(NPHASE),TMAX_STORE(NPHASE),DENMIN_STORE(NPHASE),DENMAX_STORE(NPHASE)
                REAL :: T2MIN_STORE(NPHASE),T2MAX_STORE(NPHASE)
                LOGICAL :: RESET_STORE
                REAL :: INCOME


                TUPWIND_MAT_ALL(1:NPHASE, 1: NSMALL_COLM)  =0.0
                DENUPWIND_MAT_ALL(1:NPHASE, 1: NSMALL_COLM)=0.0
                IF(IGOT_T2==1) T2UPWIND_MAT_ALL(1:NPHASE, 1: NSMALL_COLM) =0.0


                DO CV_NODI=1,CV_NONODS
                    DO COUNT=SMALL_FINDRM(CV_NODI), SMALL_FINDRM(CV_NODI+1)-1

                        CV_NODJ=SMALL_COLM(COUNT)

                        ! for outgoing information to CV_NODI ...

                        INCOME=0.0

                        DO IPHASE=1,NPHASE
                            !       CV_NODI_IPHA = CV_NODI + (IPHASE-1)*CV_NONODS
                            !       CV_NODJ_IPHA = CV_NODJ + (IPHASE-1)*CV_NONODS
                            IF ( LIM_VOL_ADJUST ) THEN
                                RESET_STORE = .FALSE.
                                CALL CAL_LIM_VOL_ADJUST( TMIN_STORE(IPHASE), TMIN_ALL(IPHASE,:), T_ALL(IPHASE,:), TMIN_NOD_ALL(IPHASE,:), RESET_STORE, MASS_CV, &
                                    CV_NODI, CV_NODJ, 1, CV_NONODS, INCOME )
                                CALL CAL_LIM_VOL_ADJUST( TMAX_STORE(IPHASE), TMAX_ALL(IPHASE,:), T_ALL(IPHASE,:), TMAX_NOD_ALL(IPHASE,:), RESET_STORE, MASS_CV, &
                                    CV_NODI, CV_NODJ, 1, CV_NONODS, INCOME )
                                CALL CAL_LIM_VOL_ADJUST( DENMIN_STORE(IPHASE), DENMIN_ALL(IPHASE,:), DEN_ALL(IPHASE,:), DENMIN_NOD_ALL(IPHASE,:), RESET_STORE, MASS_CV, &
                                    CV_NODI, CV_NODJ, 1, CV_NONODS, INCOME )
                                CALL CAL_LIM_VOL_ADJUST( DENMAX_STORE(IPHASE), DENMAX_ALL(IPHASE,:), DEN_ALL(IPHASE,:), DENMAX_NOD_ALL(IPHASE,:), RESET_STORE, MASS_CV, &
                                    CV_NODI, CV_NODJ, 1, CV_NONODS, INCOME )

                                IF(IGOT_T2==1) THEN
                                    CALL CAL_LIM_VOL_ADJUST( T2MIN_STORE(IPHASE), T2MIN_ALL(IPHASE,:), T2_ALL(IPHASE,:), T2MIN_NOD_ALL(IPHASE,:), RESET_STORE, MASS_CV, &
                                        CV_NODI, CV_NODJ, 1, CV_NONODS, INCOME )
                                    CALL CAL_LIM_VOL_ADJUST( T2MAX_STORE(IPHASE), T2MAX_ALL(IPHASE,:), T2_ALL(IPHASE,:), T2MAX_NOD_ALL(IPHASE,:), RESET_STORE, MASS_CV, &
                                        CV_NODI, CV_NODJ, 1, CV_NONODS, INCOME )
                                END IF

                            END IF
                        END DO

                        ! ********PUT INTO MATRIX*******************************
                        ! Populate  limiting matrix based on max and min values.
                        COUNT_OUT = COUNT
                        DO IPHASE=1,NPHASE
                            IF(T_ALL( IPHASE, CV_NODI ).GT.T_ALL( IPHASE, CV_NODJ )) THEN
                                TUPWIND_MAT_ALL( IPHASE, COUNT_OUT ) = TMAX_ALL( IPHASE, CV_NODI )
                                DENUPWIND_MAT_ALL( IPHASE, COUNT_OUT ) = DENMAX_ALL( IPHASE, CV_NODI )
                                IF(IGOT_T2==1) THEN
                                    T2UPWIND_MAT_ALL( IPHASE, COUNT_OUT ) = T2MAX_ALL( IPHASE, CV_NODI )
                                ENDIF
                            ELSE
                                TUPWIND_MAT_ALL( IPHASE, COUNT_OUT ) = TMIN_ALL( IPHASE, CV_NODI )
                                DENUPWIND_MAT_ALL( IPHASE, COUNT_OUT ) = DENMIN_ALL( IPHASE, CV_NODI )
                                IF(IGOT_T2==1) THEN
                                    T2UPWIND_MAT_ALL( IPHASE, COUNT_OUT ) = T2MIN_ALL( IPHASE, CV_NODI )
                                ENDIF
                            ENDIF
                        END DO

                        DO IPHASE=1,NPHASE
                            IF ( LIM_VOL_ADJUST ) THEN
                                RESET_STORE = .TRUE.
                                CALL CAL_LIM_VOL_ADJUST(TMIN_STORE(IPHASE),TMIN_ALL(IPHASE,:),T_ALL(IPHASE,:),TMIN_NOD_ALL(IPHASE,:),RESET_STORE,MASS_CV, &
                                    CV_NODI, CV_NODJ, 1, CV_NONODS, INCOME )
                                CALL CAL_LIM_VOL_ADJUST(TMAX_STORE(IPHASE),TMAX_ALL(IPHASE,:),T_ALL(IPHASE,:),TMAX_NOD_ALL(IPHASE,:),RESET_STORE,MASS_CV, &
                                    CV_NODI, CV_NODJ, 1, CV_NONODS, INCOME )

                                CALL CAL_LIM_VOL_ADJUST(DENMIN_STORE(IPHASE),DENMIN_ALL(IPHASE,:),DEN_ALL(IPHASE,:),DENMIN_NOD_ALL(IPHASE,:),RESET_STORE,MASS_CV, &
                                    CV_NODI, CV_NODJ, 1, CV_NONODS, INCOME )
                                CALL CAL_LIM_VOL_ADJUST(DENMAX_STORE(IPHASE),DENMAX_ALL(IPHASE,:),DEN_ALL(IPHASE,:),DENMAX_NOD_ALL(IPHASE,:),RESET_STORE,MASS_CV, &
                                    CV_NODI, CV_NODJ, 1, CV_NONODS, INCOME )

                                IF ( IGOT_T2 == 1 ) THEN
                                    CALL CAL_LIM_VOL_ADJUST(T2MIN_STORE(IPHASE),T2MIN_ALL(IPHASE,:),T2_ALL(IPHASE,:),T2MIN_NOD_ALL(IPHASE,:),RESET_STORE,MASS_CV, &
                                        CV_NODI, CV_NODJ, 1, CV_NONODS, INCOME )
                                    CALL CAL_LIM_VOL_ADJUST(T2MAX_STORE(IPHASE),T2MAX_ALL(IPHASE,:),T2_ALL(IPHASE,:),T2MAX_NOD_ALL(IPHASE,:),RESET_STORE,MASS_CV, &
                                        CV_NODI, CV_NODJ, 1, CV_NONODS, INCOME )
                                END IF
                            END IF
                        END DO
                    END DO
                END DO

                RETURN

            END SUBROUTINE CALC_LIMIT_MATRIX_MAX_MIN



    END SUBROUTINE ISOTROPIC_LIMITER_ALL


    !> Calculate surface element, surface control volume: SELE, CV_SILOC, U_SLOC2LOC, CV_SLOC2LOC for a face on the
    !> boundary of the domain
    SUBROUTINE CALC_SELE( ELE, ELE3, SELE, CV_SILOC, CV_ILOC, U_SLOC2LOC, CV_SLOC2LOC, &
        FACE_ELE, gi, CV_funs, Mdims, CV_GIdims, &
        CV_NDGLN, U_NDGLN, CV_SNDGLN, U_SNDGLN )
        IMPLICIT NONE
        INTEGER, intent( in ) :: ELE, CV_ILOC, gi
        type(multi_dimensions), intent(in) :: Mdims
        type(multi_shape_funs), intent(in) :: CV_funs
        type(multi_GI_dimensions), intent(in) :: CV_GIdims
        INTEGER, DIMENSION( : ), intent( in ) :: CV_NDGLN ! (Mdims%cv_nloc*Mdims%totele)
        INTEGER, DIMENSION( : ), intent( in ) :: U_NDGLN  ! (Mdims%u_nloc*Mdims%totele)
        INTEGER, DIMENSION( : ), intent( in ) :: CV_SNDGLN ! (Mdims%cv_snloc*Mdims%totele)
        INTEGER, DIMENSION( : ), intent( in ) :: U_SNDGLN  ! (Mdims%u_snloc*Mdims%totele)
        INTEGER, DIMENSION( :, : ), intent( in ) :: FACE_ELE !(Mdims%totele*IFACE)
        INTEGER, intent( inout ) :: SELE, ELE3, CV_SILOC
        INTEGER, DIMENSION( : ), intent( inout ) :: U_SLOC2LOC !(CV_SKLOC)
        INTEGER, DIMENSION( : ), intent( inout ) :: CV_SLOC2LOC
        ! local variables
        INTEGER :: IFACE, ELE2, SELE2, CV_JLOC, CV_JNOD, &
            U_JLOC, U_JNOD, CV_SKNOD, &
            U_SKLOC, U_SKNOD, CV_SKLOC, CV_SKLOC2, I
        LOGICAL :: FOUND
        INTEGER, DIMENSION( Mdims%cv_snloc ) :: LOG_ON_BOUND
        log_on_bound= -66666
        !ewrite(3,*)'In Calc_Sele'
        I = 1
        DO CV_JLOC = 1, Mdims%cv_nloc
            CV_JNOD = CV_NDGLN( ( ELE - 1 ) * Mdims%cv_nloc + CV_JLOC )
            IF ( .NOT. cv_funs%cvfem_on_face( CV_JLOC, gi ) ) THEN
                LOG_ON_BOUND( I ) = CV_JNOD
                I = I + 1
            END IF
        END DO
        SELE = 0
        ELE3 = 0
        ! What face are we on
        DO IFACE = 1, CV_GIdims%nface
            ELE2 = FACE_ELE( IFACE, ELE )
            SELE2 = MAX( 0, - ELE2 )
            ELE2 = MAX( 0, + ELE2 )
            IF ( SELE2 /= 0 ) THEN
                FOUND = .TRUE.
                DO CV_SKLOC = 1, Mdims%cv_snloc
                    CV_SKNOD = CV_SNDGLN( ( SELE2 - 1 ) * Mdims%cv_snloc + CV_SKLOC )
                    DO CV_SKLOC2 = 1, Mdims%cv_snloc
                        IF ( CV_SKNOD == LOG_ON_BOUND( CV_SKLOC2 ) ) THEN
                            FOUND = .FALSE.
                            EXIT
                        ENDIF
                    END DO
                    IF(.NOT.FOUND) EXIT
                END DO
                IF( FOUND ) THEN
                    SELE = SELE2
                    ELE3 = ELE2
                    exit
                ENDIF
            END IF
        END DO

        Conditional_Sele: IF ( SELE /= 0 ) THEN
            DO CV_SKLOC = 1, Mdims%cv_snloc
                CV_SKNOD = CV_SNDGLN( ( SELE - 1 ) * Mdims%cv_snloc + CV_SKLOC )
                DO CV_JLOC = 1, Mdims%cv_nloc
                    CV_JNOD = CV_NDGLN( ( ELE - 1 ) * Mdims%cv_nloc + CV_JLOC )
                    IF( CV_SKNOD == CV_JNOD ) EXIT
                END DO
                CV_SLOC2LOC( CV_SKLOC ) = CV_JLOC
                IF( CV_JLOC == CV_ILOC ) CV_SILOC = CV_SKLOC
            END DO

            ! Calculate U_SLOC2LOC
            DO U_SKLOC = 1, Mdims%u_snloc
                U_SKNOD = U_SNDGLN( ( SELE - 1 ) * Mdims%u_snloc + U_SKLOC )
                DO U_JLOC = 1, Mdims%u_nloc
                    U_JNOD = U_NDGLN( ( ELE - 1 ) * Mdims%u_nloc + U_JLOC )
                    IF( U_SKNOD == U_JNOD ) EXIT
                END DO
                U_SLOC2LOC( U_SKLOC ) = U_JLOC
            END DO
        END IF Conditional_Sele
        RETURN
    END SUBROUTINE CALC_SELE




    !> This subroutine caculates the discretised cty eqn acting on the velocities i.e. Mmat%CT, Mmat%CT_RHS
    !> It also computes the gradient matrix using the DCVFE method
    SUBROUTINE PUT_IN_CT_RHS( GET_C_IN_CV_ADVDIF_AND_CALC_C_CV, ct_rhs_phase_cv_nodi, ct_rhs_phase_cv_nodj, &
        final_phase, Mdims, CV_funs, ndgln, Mmat, GI, between_elements, on_domain_boundary, &
        ELE, ELE2, SELE, MASS_ELE, JCOUNT_KLOC, JCOUNT_KLOC2, ICOUNT_KLOC, ICOUNT_KLOC2, &
        C_JCOUNT_KLOC, C_JCOUNT_KLOC2, C_ICOUNT_KLOC, C_ICOUNT_KLOC2, U_OTHER_LOC, &
        U_SLOC2LOC, CV_SLOC2LOC, SCVDETWEI, CVNORMX_ALL, DEN_ALL, CV_NODI, CV_NODJ, &
        WIC_U_BC_ALL, WIC_P_BC_ALL,SUF_P_BC_ALL,&
        UGI_COEF_ELE_ALL,  &
        UGI_COEF_ELE2_ALL,  &
        NDOTQ, NDOTQOLD, LIMDT, LIMDTOLD, &
        FTHETA_T2, ONE_M_FTHETA_T2OLD, FTHETA_T2_J, ONE_M_FTHETA_T2OLD_J, integrate_other_side_and_not_boundary, &
        loc_u, THETA_VEL, &
        UDGI_IMP_ALL, RCON, RCON_J, NDOTQ_IMP, X_ALL, SUF_D_BC_ALL, gravty) !<= local memory sent down for speed...
        IMPLICIT NONE
        ! IF more_in_ct THEN PUT AS MUCH AS POSSIBLE INTO Mmat%CT MATRIX
        !    LOGICAL, PARAMETER :: more_in_ct=.false.
        INTEGER, intent( in ) :: GI, &
            CV_NODI, CV_NODJ, ELE, ELE2, SELE, final_phase
        type(multi_dimensions), intent(in) :: Mdims
        type(multi_shape_funs), intent(in) :: CV_funs
        type(multi_ndgln), intent(in) :: ndgln
        type (multi_matrices), intent(inout) :: Mmat
        REAL, DIMENSION( :, :, : ), intent( in ) :: loc_u
        LOGICAL, intent( in ) :: integrate_other_side_and_not_boundary, between_elements, on_domain_boundary,&
            GET_C_IN_CV_ADVDIF_AND_CALC_C_CV
        INTEGER, DIMENSION( : ), intent( in ) :: JCOUNT_KLOC, JCOUNT_KLOC2, ICOUNT_KLOC, ICOUNT_KLOC2, U_OTHER_LOC
        INTEGER, DIMENSION( : ), intent( in ) :: C_JCOUNT_KLOC, C_JCOUNT_KLOC2, C_ICOUNT_KLOC, C_ICOUNT_KLOC2
        INTEGER, DIMENSION( : ), intent( in ) :: U_SLOC2LOC
        INTEGER, DIMENSION( : ), intent( in ) :: CV_SLOC2LOC
        REAL, DIMENSION( :, :, : ), intent( inout ) :: SUF_P_BC_ALL
        REAL, DIMENSION( : ), intent( inout ) :: ct_rhs_phase_cv_nodi, ct_rhs_phase_cv_nodj
        REAL, DIMENSION( :, :, : ), intent( in ) :: UGI_COEF_ELE_ALL, UGI_COEF_ELE2_ALL
        REAL, DIMENSION( : ), intent( in ) :: SCVDETWEI, MASS_ELE
        REAL, DIMENSION( :, : ), intent( in ) :: CVNORMX_ALL
        REAL, DIMENSION( :, : ), intent( in ) :: DEN_ALL
        REAL, DIMENSION( : ), intent( in ) :: NDOTQ, NDOTQOLD, LIMDT, LIMDTOLD
        REAL, DIMENSION( : ), intent( in ) :: THETA_VEL
        integer, dimension(:,:,:) :: WIC_U_BC_ALL, WIC_P_BC_ALL
        REAL,  DIMENSION( : ), intent( in ) :: FTHETA_T2, ONE_M_FTHETA_T2OLD, FTHETA_T2_J, ONE_M_FTHETA_T2OLD_J
        ! local memory sent down for speed...
        REAL,  DIMENSION( Mdims%ndim, final_phase ), intent( inout ) :: UDGI_IMP_ALL
        REAL,  DIMENSION( final_phase ), intent( inout ) :: RCON, RCON_J, NDOTQ_IMP
        !Variable to account for boundary conditions if using GET_C_IN_CV_ADVDIF_AND_CALC_C_CV
        real, dimension (Mdims%ndim, final_phase, Mdims%u_nloc ) :: Bound_ele_correct
        ! coordinates
        real, dimension(:,:), pointer :: X_ALL
        !density
        REAL, DIMENSION(:,:,: ), pointer :: SUF_D_BC_ALL
        !gravity
        REAL :: gravty
        ! Local variables...
        INTEGER :: U_KLOC, U_KLOC2, IPHASE, U_SKLOC, u_iloc, u_siloc
        real :: Mass_corrector = 0.0, auxR = 0.0

        !If using Mmat%C_CV prepare Bound_ele_correct and Bound_ele2_correct to correctly apply the BCs
        if (Mmat%CV_pressure) call introduce_C_CV_boundary_conditions(Bound_ele_correct)

        DO U_KLOC = 1, Mdims%u_nloc
            RCON = SCVDETWEI( GI ) * (  FTHETA_T2 * LIMDT + ONE_M_FTHETA_T2OLD * LIMDTOLD * THETA_VEL) &
                * CV_funs%sufen( U_KLOC, GI ) / DEN_ALL( :, CV_NODI )
            DO IPHASE = 1,final_phase
                Mmat%CT( :, IPHASE, JCOUNT_KLOC( U_KLOC ) ) = Mmat%CT( :, IPHASE, JCOUNT_KLOC( U_KLOC ) ) &
                    + rcon(IPHASE) * UGI_COEF_ELE_ALL( :, IPHASE, U_KLOC ) * CVNORMX_ALL( :, GI )
            END DO
            IF(GET_C_IN_CV_ADVDIF_AND_CALC_C_CV) THEN
                rcon = SCVDETWEI( GI ) * CV_funs%sufen( U_KLOC, GI )
                DO IPHASE=1,final_phase!Mdims%nphase
                    IF ( between_elements) THEN
                        ! bias the weighting towards bigger eles - works with 0.25 and 0.1 and not 0.01.
                        !This is to perform the average between two DG pressures (same mass => 0.5)
                        auxR = 0.25!<= original!0.5 seems similar, should try up to 2
                        Mass_corrector = (MASS_ELE( ELE2 ) + auxR * MASS_ELE( ELE ))/( (1.+auxR) *(MASS_ELE( ELE ) + MASS_ELE( ELE2 )))
                        !Mass_corrector = MASS_ELE( ELE2 )/(MASS_ELE( ELE2 ) + MASS_ELE( ELE ) )!<=this seems to work

                        Mmat%C_CV( :, IPHASE, C_JCOUNT_KLOC( U_KLOC ) ) &
                            = Mmat%C_CV( :, IPHASE, C_JCOUNT_KLOC( U_KLOC ) ) &
                            + rcon(IPHASE) * CVNORMX_ALL( :, GI ) * Mass_corrector
                    else
                        Mmat%C_CV( :, IPHASE, C_JCOUNT_KLOC( U_KLOC ) ) &
                            = Mmat%C_CV( :, IPHASE, C_JCOUNT_KLOC( U_KLOC ) ) &
                            + rcon(IPHASE) * CVNORMX_ALL( :, GI ) * Bound_ele_correct(:, IPHASE, U_KLOC)
                    endif
                END DO
            ENDIF
            ! flux from the other side (change of sign because normal is -ve)...
            if ( integrate_other_side_and_not_boundary ) then
                RCON_J = SCVDETWEI( GI ) * ( FTHETA_T2_J* LIMDT + ONE_M_FTHETA_T2OLD_J * LIMDTOLD * THETA_VEL)  &
                    * CV_funs%sufen( U_KLOC, GI ) / DEN_ALL( :, CV_NODJ )
                DO IPHASE = 1,final_phase
                    Mmat%CT( :, IPHASE, ICOUNT_KLOC( U_KLOC ) ) = Mmat%CT( :, IPHASE, ICOUNT_KLOC( U_KLOC ) ) &
                        - RCON_J(IPHASE) * UGI_COEF_ELE_ALL( :, IPHASE, U_KLOC ) * CVNORMX_ALL( :, GI )
                END DO
                IF(GET_C_IN_CV_ADVDIF_AND_CALC_C_CV) THEN
                    RCON_J = SCVDETWEI( GI ) * CV_funs%sufen( U_KLOC, GI )
                    DO IPHASE=1,final_phase!Mdims%nphase
                        IF ( between_elements ) THEN
                            Mmat%C_CV( :, IPHASE, C_ICOUNT_KLOC( U_KLOC ) ) &
                                = Mmat%C_CV( :, IPHASE, C_ICOUNT_KLOC( U_KLOC ) ) &
                                - RCON_J(IPHASE) * CVNORMX_ALL( :, GI )* Mass_corrector!(1.- Mass_corrector)
                        else
                            Mmat%C_CV( :, IPHASE, C_ICOUNT_KLOC( U_KLOC ) ) &
                                = Mmat%C_CV( :, IPHASE, C_ICOUNT_KLOC( U_KLOC ) ) &
                                - RCON_J(IPHASE) * CVNORMX_ALL( :, GI )* Bound_ele_correct(:, IPHASE, U_KLOC)!Bound_ele_correct unnecessary here?
                        endif
                    END DO
                ENDIF
            end if  ! endof if ( integrate_other_side_and_not_boundary ) then
        END DO
        IF ( on_domain_boundary ) THEN
            UDGI_IMP_ALL=0.0
            DO U_KLOC = 1, Mdims%u_nloc
                DO IPHASE = 1,final_phase
                    UDGI_IMP_ALL(:,IPHASE) = UDGI_IMP_ALL(:,IPHASE) + CV_funs%sufen( U_KLOC, GI ) * &
                        UGI_COEF_ELE_ALL( :, IPHASE, U_KLOC ) * LOC_U( :, IPHASE, U_KLOC )
                END DO
            END DO
            DO IPHASE = 1,final_phase
                NDOTQ_IMP(IPHASE)= SUM( CVNORMX_ALL( :,GI ) * UDGI_IMP_ALL(:,IPHASE) )
            END DO
            ct_rhs_phase_cv_nodi=ct_rhs_phase_cv_nodi &
                - SCVDETWEI( GI ) * (  ( &
                ONE_M_FTHETA_T2OLD * LIMDTOLD * (NDOTQOLD -NDOTQ_IMP*THETA_VEL) &
                + FTHETA_T2  * LIMDT * (NDOTQ-NDOTQ_IMP) &
                ) / DEN_ALL( :, CV_NODI ) )
        ELSE
            ct_rhs_phase_cv_nodi=ct_rhs_phase_cv_nodi &
                - SCVDETWEI( GI ) * (  ( &
                ONE_M_FTHETA_T2OLD * LIMDTOLD * NDOTQOLD * (1.-THETA_VEL) &
                ) / DEN_ALL( :, CV_NODI )   )
            ! flux from the other side (change of sign because normal is -ve)...
            if ( integrate_other_side_and_not_boundary ) then
                ct_rhs_phase_cv_nodj=ct_rhs_phase_cv_nodj &
                    + SCVDETWEI( GI ) * ( ( &
                    ONE_M_FTHETA_T2OLD_J * LIMDTOLD * NDOTQOLD * (1.-THETA_VEL) &
                    ) / DEN_ALL( :, CV_NODJ ) )
            end if
        END IF
        IF ( between_elements ) THEN
            ! We have a discontinuity between elements so integrate along the face...
            DO U_SKLOC = 1, Mdims%u_snloc
                U_KLOC = U_SLOC2LOC(U_SKLOC)
                U_KLOC2 = U_OTHER_LOC( U_KLOC )
                RCON = SCVDETWEI( GI ) * (  FTHETA_T2 * LIMDT + ONE_M_FTHETA_T2OLD * LIMDTOLD * THETA_VEL) &
                    * CV_funs%sufen( U_KLOC, GI ) / DEN_ALL( :, CV_NODI  )
                DO IPHASE = 1,final_phase
                    Mmat%CT( :, IPHASE, JCOUNT_KLOC2( U_KLOC2 ) ) &
                        = Mmat%CT( :, IPHASE, JCOUNT_KLOC2( U_KLOC2 ) ) &
                        + rcon(IPHASE) * UGI_COEF_ELE2_ALL( :, IPHASE, U_KLOC2 ) * CVNORMX_ALL( :, GI )
                END DO
                IF(GET_C_IN_CV_ADVDIF_AND_CALC_C_CV) THEN
                    RCON = SCVDETWEI( GI ) * CV_funs%sufen( U_KLOC, GI )
                    DO IPHASE=1,final_phase!Mdims%nphase
                        Mmat%C_CV( :, IPHASE, C_JCOUNT_KLOC2( U_KLOC2 ) ) &
                            = Mmat%C_CV( :, IPHASE, C_JCOUNT_KLOC2( U_KLOC2 ) ) &
                            + RCON(IPHASE) * CVNORMX_ALL( :, GI )* (1.- Mass_corrector)
                    END DO
                ENDIF
                ! flux from the other side (change of sign because normal is -ve)...
                if ( integrate_other_side_and_not_boundary ) then
                    RCON_J = SCVDETWEI( GI ) * ( FTHETA_T2_J* LIMDT + ONE_M_FTHETA_T2OLD_J * LIMDTOLD * THETA_VEL) &
                        * CV_funs%sufen( U_KLOC, GI ) / DEN_ALL( :, CV_NODJ )
                    DO IPHASE=1,final_phase
                        Mmat%CT( :, IPHASE, ICOUNT_KLOC2( U_KLOC2 ) ) &
                            = Mmat%CT( :, IPHASE, ICOUNT_KLOC2( U_KLOC2 ) ) &
                            - RCON_J(IPHASE) * UGI_COEF_ELE2_ALL( :, IPHASE, U_KLOC2 ) * CVNORMX_ALL( :, GI )
                    END DO
                    IF(GET_C_IN_CV_ADVDIF_AND_CALC_C_CV) THEN
                        RCON_J = SCVDETWEI( GI ) * CV_funs%sufen( U_KLOC, GI )
                        DO IPHASE=1,final_phase!Mdims%nphase
                            Mmat%C_CV( :, IPHASE, C_ICOUNT_KLOC2( U_KLOC2 ) ) &
                                = Mmat%C_CV( :, IPHASE, C_ICOUNT_KLOC2( U_KLOC2 ) ) &
                                - RCON_J(IPHASE) * CVNORMX_ALL( :, GI )* (1.-Mass_corrector)!Mass_corrector
                        END DO
                    ENDIF
                end if  ! endof if ( integrate_other_side_and_not_boundary ) then
            END DO
        END IF ! endof IF ( between_elements ) THEN
        RETURN
    contains

        !>This subroutine populates Bound_ele_correct and Bound_ele2_correct to properly apply the BCs when creating the
        !>Mmat%C_CV matrix
        subroutine introduce_C_CV_boundary_conditions(Bound_ele_correct)
            implicit none
            real, dimension(:,:,:), intent(out) :: Bound_ele_correct
            !Local variables
            integer :: IPHASE, U_INOD, ipres, i, n_bcs, CV_SKLOC, CV_KLOC
            logical, save :: show_warn_msg = .true.
            logical, save :: have_been_read = .false.
            logical, save :: hydrostatic_bc
            real, save :: top_domain
            real :: P_BC_GI, D_BC_GI, Z_GI, SHAPE_GI
            !By default no modification is required
            Bound_ele_correct = 1.0
            if (.not. have_been_read) then
              top_domain = maxval(X_ALL(Mdims%ndim, :))
              call allmax(top_domain)
              have_been_read = .true.
            end if
            !Get vertical coordinate of top of the domain
            IF ( on_domain_boundary ) THEN
                !By default the position must not be added to the matrix
                Bound_ele_correct = 0.!<= P in the CV == P in the BC, it is done this way
                !If Mmat%C_CV formulation, apply weak pressure boundary conditions if any
                DO IPRES = 1, 1!Mdims%npres! sprint_to_do why not npres???
                    IF( WIC_P_BC_ALL( 1,IPRES,SELE ) == WIC_P_BC_DIRICHLET ) THEN
                        DO U_SILOC = 1, Mdims%u_snloc
                            U_ILOC = U_SLOC2LOC( U_SILOC )
                            U_INOD = ndgln%u( ( ELE - 1 ) * Mdims%u_nloc + U_ILOC )
                            DO IPHASE =  1+(IPRES-1)*Mdims%n_in_pres, IPRES*Mdims%n_in_pres!Will this work for Nphases-1
                                !We give priority to velocity boundary conditions
                                if (WIC_U_BC_ALL( 1, IPHASE, SELE ) /= WIC_U_BC_DIRICHLET ) then
                                    !Only in the boundaries with a defined pressure it needs to be added into
                                    !the matrix and into the RHS

                                    n_bcs = option_count("/material_phase["// int2str( iphase - 1)//"]/scalar_field::Pressure/prognostic/boundary_conditions")
                                    do i = 1, n_bcs
                                        hydrostatic_bc = have_option("/material_phase["// int2str( iphase - 1)//"]/scalar_field::Pressure/prognostic/boundary_conditions["//int2str(i-1)//"]/type::dirichlet/hydrostatic_boundaries")
                                    end do

                                    P_BC_GI = 0.0; D_BC_GI = 0.0; Z_GI = 0.0
                                    DO CV_SKLOC = 1, Mdims%cv_snloc
                                        CV_KLOC  = CV_SLOC2LOC( CV_SKLOC )
                                        SHAPE_GI = CV_funs%scvfen( CV_KLOC, GI )
                                        P_BC_GI  = P_BC_GI + SHAPE_GI * SUF_P_BC_ALL( 1, IPRES,  Mdims%cv_snloc*( SELE - 1 ) + CV_SKLOC )
                                        D_BC_GI  = D_BC_GI + SHAPE_GI * SUF_D_BC_ALL( 1, IPHASE, Mdims%cv_snloc*( SELE - 1 ) + CV_SKLOC )
                                        Z_GI     = Z_GI    + SHAPE_GI * X_ALL( Mdims%ndim, ndgln%cv( ( ELE - 1 ) * Mdims%cv_nloc + CV_KLOC ) )
                                    END DO

                                    if (hydrostatic_bc) then!not compatible with hydrostatic presure solver
                                        Bound_ele_correct( :, IPHASE, U_ILOC ) = 1.
                                        Mmat%U_RHS( :, IPHASE, U_INOD ) = Mmat%U_RHS( :, IPHASE, U_INOD ) &
                                            - CVNORMX_ALL( :, GI )* CV_funs%sufen( U_ILOC, GI )*SCVDETWEI( GI )&
                                            * ( P_BC_GI + gravty * D_BC_GI * abs( top_domain - Z_GI ) )
                                    else
                                        Bound_ele_correct( :, IPHASE, U_ILOC ) = 1.
                                        Mmat%U_RHS( :, IPHASE, U_INOD ) = Mmat%U_RHS( :, IPHASE, U_INOD ) &
                                            - CVNORMX_ALL( :, GI )* CV_funs%sufen( U_ILOC, GI )*SCVDETWEI( GI )&
                                            * P_BC_GI
                                    endif

                                else
                                    if (show_warn_msg) then
                                        ewrite(0,*) "WARNING: One or more boundaries have velocity and pressure boundary conditions."
                                        show_warn_msg = .false.
                                    end if
                                end if
                            end do
                        end do
                    end if
                end do
            end if
        end subroutine introduce_C_CV_boundary_conditions

    END SUBROUTINE PUT_IN_CT_RHS


    !> For the anisotropic limiting scheme we find the upwind values
    !> by interpolation using the subroutine FINPTS or IFINPTS; the upwind
    !> value for each node pair is stored in the matrices TUPWIND AND
    SUBROUTINE CALC_ANISOTROP_LIM(&
        ! Caculate the upwind values stored in matrix form...
        Mmat, T_ALL, TOLD_ALL, DEN_ALL, DENOLD_ALL, T2_ALL, T2OLD_ALL, &
        FEMT_ALL, FEMTOLD_ALL, FEMDEN_ALL, FEMDENOLD_ALL, FEMT2_ALL, FEMT2OLD_ALL, USE_FEMT, &
        TUPWIND_MAT_ALL, TOLDUPWIND_MAT_ALL, DENUPWIND_MAT_ALL, DENOLDUPWIND_MAT_ALL, &
        T2UPWIND_MAT_ALL, T2OLDUPWIND_MAT_ALL, &
        IGOT_T2, NPHASE, CV_NONODS,CV_NLOC, TOTELE, CV_NDGLN, &
        SMALL_FINDRM, SMALL_CENTRM, SMALL_COLM,NSMALL_COLM, &
        X_NDGLN, X_NONODS, NDIM, &
        X_ALL, XC_CV_ALL, use_reflect)
        IMPLICIT NONE
        type (multi_matrices), intent(inout) :: Mmat
        INTEGER, intent( in ) :: CV_NONODS,X_NONODS,TOTELE,CV_NLOC, &
            NSMALL_COLM, NDIM,IGOT_T2,NPHASE
        REAL, DIMENSION( :, : ), intent( in ) :: T_ALL,TOLD_ALL,DEN_ALL,DENOLD_ALL
        REAL, DIMENSION( :,:), intent( in ), pointer :: T2_ALL,T2OLD_ALL
        REAL, DIMENSION( :, :), intent( in ) :: FEMT_ALL,FEMTOLD_ALL,FEMDEN_ALL,FEMDENOLD_ALL
        REAL, DIMENSION( :, :), intent( in ) :: FEMT2_ALL,FEMT2OLD_ALL
        LOGICAL, intent( in ) :: USE_FEMT, use_reflect ! Use the FEM solns rather than CV's when interpolating soln
        REAL, DIMENSION( :, : ), intent( inout ) :: TUPWIND_MAT_ALL, TOLDUPWIND_MAT_ALL, &
            DENUPWIND_MAT_ALL, DENOLDUPWIND_MAT_ALL
        REAL, DIMENSION( :, : ), intent( inout ) :: T2UPWIND_MAT_ALL, T2OLDUPWIND_MAT_ALL
        REAL, DIMENSION( :,: ), intent( in ) :: X_ALL
        INTEGER, DIMENSION(: ), intent( in ) :: X_NDGLN
        INTEGER, DIMENSION( : ), intent( in ) :: CV_NDGLN
        INTEGER, DIMENSION( : ), intent( in) :: SMALL_FINDRM
        INTEGER, DIMENSION( : ), intent( in ) :: SMALL_COLM
        INTEGER, DIMENSION( : ), intent( in) :: SMALL_CENTRM
        REAL, DIMENSION( NDIM, CV_NONODS), intent( in ) :: XC_CV_ALL
        ! local variables...
        INTEGER :: NFIELD, IMID, NOD, IFIELD
        REAL, DIMENSION( :, : ), ALLOCATABLE :: F_ALL, FEMF_ALL, FUPWIND_MAT_ALL


        ! Pack all the variables in:
        ! Always pack in the T & TOLD & T2, T2OLD variables
        NFIELD=(4 + 2*IGOT_T2)*NPHASE

        ALLOCATE( FUPWIND_MAT_ALL(NFIELD,NSMALL_COLM) )
        ALLOCATE( F_ALL(NFIELD, CV_NONODS), FEMF_ALL(NFIELD, CV_NONODS)  )
        F_ALL(1:NPHASE,            :)=T_ALL(1:NPHASE, :)
        F_ALL(1+NPHASE:  2*NPHASE, :)=TOLD_ALL(1:NPHASE, :)
        F_ALL(1+2*NPHASE:3*NPHASE, :)=DEN_ALL(1:NPHASE, :)
        F_ALL(1+3*NPHASE:4*NPHASE, :)=DENOLD_ALL(1:NPHASE, :)

        IF(IGOT_T2.NE.0) THEN
            F_ALL(1+4*NPHASE:5*NPHASE, :)=T2_ALL(1:NPHASE, :)
            F_ALL(1+5*NPHASE:6*NPHASE, :)=T2OLD_ALL(1:NPHASE, :)
        ENDIF
        ! femf:
        FEMF_ALL(1:NPHASE,            :)=FEMT_ALL(1:NPHASE, :)
        FEMF_ALL(1+NPHASE:  2*NPHASE, :)=FEMTOLD_ALL(1:NPHASE, :)
        FEMF_ALL(1+2*NPHASE:3*NPHASE, :)=FEMDEN_ALL(1:NPHASE, :)
        FEMF_ALL(1+3*NPHASE:4*NPHASE, :)=FEMDENOLD_ALL(1:NPHASE, :)

        IF(IGOT_T2.NE.0) THEN
            FEMF_ALL(1+4*NPHASE:5*NPHASE, :)=FEMT2_ALL(1:NPHASE, :)
            FEMF_ALL(1+5*NPHASE:6*NPHASE, :)=FEMT2OLD_ALL(1:NPHASE, :)
        ENDIF


        !Find upwind field values for limiting
        CALL CALC_ANISOTROP_LIM_VALS( Mmat, F_ALL, FEMF_ALL, USE_FEMT, FUPWIND_MAT_ALL,  &
            NFIELD,CV_NONODS,CV_NLOC,TOTELE,CV_NDGLN, SMALL_FINDRM,&
            SMALL_COLM,NSMALL_COLM, X_NDGLN,X_NONODS,NDIM, X_ALL, XC_CV_ALL, use_reflect)

        ! make sure the diagonal is equal to the value:
        DO NOD=1,CV_NONODS
            IMID=SMALL_CENTRM(NOD)
            DO IFIELD=1,NFIELD
                FUPWIND_MAT_ALL( IFIELD, IMID)=F_ALL( IFIELD, NOD)
            END DO
        END DO


        TUPWIND_MAT_ALL(1:NPHASE,      :)=FUPWIND_MAT_ALL(1:NPHASE, :)
        TOLDUPWIND_MAT_ALL(1:NPHASE,   :)=FUPWIND_MAT_ALL(1+NPHASE:2*NPHASE, :)
        DENUPWIND_MAT_ALL(1:NPHASE,    :)=FUPWIND_MAT_ALL(2*NPHASE+1:3*NPHASE, :)
        DENOLDUPWIND_MAT_ALL(1:NPHASE, :)=FUPWIND_MAT_ALL(3*NPHASE+1:4*NPHASE, :)

        IF(IGOT_T2.NE.0) THEN
            T2UPWIND_MAT_ALL(1:NPHASE,    :)=FUPWIND_MAT_ALL(4*NPHASE+1:5*NPHASE, :)
            T2OLDUPWIND_MAT_ALL(1:NPHASE, :)=FUPWIND_MAT_ALL(5*NPHASE+1:6*NPHASE, :)
        ENDIF
        deallocate(FUPWIND_MAT_ALL, F_ALL, FEMF_ALL)
        contains

            SUBROUTINE CALC_ANISOTROP_LIM_VALS( &
                ! Caculate the upwind values stored in matrix form...
                Mmat, T_ALL, &
                FEMT_ALL, USE_FEMT, &
                TUPWIND_ALL, &
                NFIELD,NONODS,CV_NLOC,TOTELE,CV_NDGLN, &
                SMALL_FINDRM,SMALL_COLM,NSMALL_COLM, &
                X_NDGLN,X_NONODS,NDIM, &
                X_ALL, XC_CV_ALL, use_reflect)
                ! For the anisotropic limiting scheme we find the upwind values
                ! by interpolation using the subroutine FINPTS or IFINPTS; the upwind
                ! value for each node pair is stored in the matrices TUPWIND AND
                IMPLICIT NONE
                type (multi_matrices), intent(inout) :: Mmat
                INTEGER, intent(in) :: NONODS,X_NONODS,TOTELE,CV_NLOC,NSMALL_COLM,NFIELD,NDIM
                REAL, DIMENSION( :, : ), intent( in ) :: T_ALL
                REAL, DIMENSION( :, : ), intent( in ) :: FEMT_ALL
                LOGICAL, intent( in ) :: USE_FEMT, use_reflect
                REAL, DIMENSION( :, : ), intent( inout ) :: TUPWIND_ALL
                INTEGER, DIMENSION( :  ), intent( in ) :: X_NDGLN
                INTEGER, DIMENSION( :  ), intent( in ) :: CV_NDGLN
                INTEGER, DIMENSION( : ), intent( in ) :: SMALL_FINDRM
                INTEGER, DIMENSION( : ), intent( in ) :: SMALL_COLM
                REAL, DIMENSION( :, : ), intent( in ) :: X_ALL
                REAL, DIMENSION( NDIM, NONODS ), intent( in ) :: XC_CV_ALL
                ! the centre of each CV is: XC_CV, YC_CV, ZC_CV

                ! Allocate memory for the interpolated upwind values
                real, dimension( :, : ), allocatable :: N!, NLX, NLY, NLZ
                real, dimension (:, :, :), allocatable :: NLX_ALL
                real, dimension( : ), allocatable :: WEIGHT, L1, L2, L3, L4
                integer, dimension( : ), allocatable :: SUB_NDGLNO, SUB_XNDGLNO, ndgln_p2top1
                INTEGER :: SUB_TOTELE, NGI,NLOC, ELE, IL_LOC, IQ_LOC, &
                    LOC_ELE = 0, SUB_ELE = 0, SUB_LIN_TOTELE = 0


                ! **********************Calculate linear shape functions...
                IF(NDIM==1) THEN
                    NLOC=1
                    NGI=2
                ELSE IF(NDIM==2) THEN
                    NLOC=3
                    NGI=3
                ELSE IF(NDIM==3) THEN
                    NLOC=4
                    NGI=4
                ENDIF
                ALLOCATE( N(NLOC,NGI))
                ALLOCATE( WEIGHT(NGI) )
                ALLOCATE( L1(NGI), L2(NGI), L3(NGI), L4(NGI) )
                allocate(NLX_ALL(size(X_ALL,1), NLOC, NGI))
                !
                ! Shape functions for triangles and tets...
                CALL TRIQUAold( L1, L2, L3, L4, WEIGHT, ndim==3, NGI )
                ! Work out the shape functions and there derivatives...
                call SHATRInew(L1, L2, L3, L4, WEIGHT,  NLOC,NGI,  N,NLX_ALL)
                ! ******************************************************************
                ! Calculate the sub elements for quadratic element SUB_NDGLNO ...
                IF(CV_NLOC==NLOC) THEN
                    SUB_TOTELE=TOTELE
                ELSE
                    IF(NDIM==1) THEN
                        sub_lin_totele=2
                    ELSE IF(NDIM==2) THEN
                        sub_lin_totele=4
                    ELSE IF(NDIM==3) THEN
                        sub_lin_totele=8
                    ENDIF
                    SUB_TOTELE= sub_lin_totele * totele

                    allocate( ndgln_p2top1( sub_lin_totele*nloc ) ) ; ndgln_p2top1 = 0
                    call conv_quad_to_lin_tri_tet( ndgln_p2top1, nloc, cv_nloc, sub_lin_totele )

                ENDIF

                ALLOCATE( SUB_NDGLNO( SUB_TOTELE*NLOC ) )
                ALLOCATE( SUB_XNDGLNO( SUB_TOTELE*NLOC ) )

                IF ( CV_NLOC==NLOC ) THEN
                    SUB_NDGLNO = CV_NDGLN
                    SUB_XNDGLNO = X_NDGLN
                ELSE

                    SUB_ELE=0
                    DO ELE = 1, TOTELE
                        DO LOC_ELE = 1, SUB_LIN_TOTELE

                            SUB_ELE = SUB_ELE + 1

                            DO IL_LOC = 1, NLOC
                                IQ_LOC = ndgln_p2top1( (loc_ELE-1)*NLOC + IL_LOC )
                                SUB_NDGLNO( (sub_ele-1)*nloc + il_loc ) = cv_ndgln( (ele-1)*cv_nloc + iq_loc )
                                SUB_XNDGLNO( (sub_ele-1)*nloc + il_loc ) = x_ndgln( (ele-1)*cv_nloc + iq_loc )
                            END DO

                        END DO
                    END DO
                    deallocate( ndgln_p2top1 )
                END IF

                ! Calculate the sub elements for quadratic element SUB_NDGLNO ...
                ! ******************************************************************
                CALL CALC_ANISOTROP_LIM_VALS2( &
                    ! Caculate the upwind values stored in matrix form...
                    Mmat, T_ALL, &
                    FEMT_ALL, USE_FEMT, &
                    TUPWIND_ALL,  &
                    NFIELD, NONODS, NLOC, NGI, SUB_TOTELE, SUB_NDGLNO, &
                    SMALL_FINDRM,SMALL_COLM, NSMALL_COLM, &
                    SUB_XNDGLNO, X_NONODS, NDIM, &
                    X_ALL, XC_CV_ALL, &
                    N, NLX_ALL, WEIGHT, use_reflect)


                DEALLOCATE( N, NLX_ALL, L1, L2, L3, L4, &
                    WEIGHT, SUB_NDGLNO, SUB_XNDGLNO )
                RETURN
            END SUBROUTINE CALC_ANISOTROP_LIM_VALS


            SUBROUTINE CALC_ANISOTROP_LIM_VALS2( &
                ! Caculate the upwind values stored in matrix form...
                Mmat, T_ALL, &
                FEMT_ALL, USE_FEMT, &
                TUPWIND_ALL,  &
                NFIELD,NONODS,NLOC,NGI,TOTELE,NDGLNO, &
                FINDRM,COLM,NCOLM, &
                X_NDGLN,X_NONODS,NDIM, &
                X_ALL, XC_CV_ALL,  &
                N,NLX_ALL, WEIGHT, use_reflect)
                ! For the anisotropic limiting scheme we find the upwind values
                ! by interpolation using the subroutine FINPTS or IFINPTS; the upwind
                ! value for each node pair is stored in the matrices TUPWIND AND
                IMPLICIT NONE
                type (multi_matrices), intent(inout) :: Mmat
                INTEGER, intent(in) :: NONODS,X_NONODS,TOTELE,NLOC,NGI,NCOLM,NFIELD,NDIM
                REAL, DIMENSION( :,: ), intent( in ) :: T_ALL
                REAL, DIMENSION(  :,: ), intent( in ) :: FEMT_ALL
                LOGICAL, intent( in ) :: USE_FEMT, use_reflect
                REAL, DIMENSION( :,:  ), intent( inout ) :: TUPWIND_ALL
                INTEGER, DIMENSION( : ), INTENT(IN) :: NDGLNO,X_NDGLN
                INTEGER, DIMENSION( : ), INTENT(IN) :: FINDRM,COLM

                REAL, DIMENSION(:,:), intent( in ) :: X_ALL
                REAL, DIMENSION( :, : ), intent( in ) :: XC_CV_ALL
                REAL, DIMENSION(:,:), INTENT(IN) :: N!,NLX,NLY,NLZ
                REAL, DIMENSION(:,:,:), INTENT(IN) :: NLX_ALL!DIMENSION(NDIM, NLOC,NGI)
                REAL, DIMENSION(:), INTENT(IN) :: WEIGHT
                !Local variables

                ! Allocate memory for the interpolated upwind values
                LOGICAL, PARAMETER :: BOUND  = .TRUE.! limiting options
                integer, dimension(:), allocatable :: NOD_FINDELE
                integer, dimension(:), allocatable ::NLIST, INLIST
                INTEGER, DIMENSION( : ), allocatable :: NOD_COLELE! Over-estimate the size of the COLELE array
                INTEGER:: NCOLEL
                logical :: recalculate_limiters

                !This memory is automatically cleaned after adapt so by checking if this is associated, it should be enough
                recalculate_limiters = .not. associated(Mmat%limiters_ELEMATWEI)
                !Associate local variables with memory stored in Mmat
                if (recalculate_limiters) then
                    allocate(Mmat%limiters_ELEMATWEI(NCOLM * NLOC))
                    allocate(Mmat%limiters_ELEMATPSI(NCOLM))
                    allocate(NOD_FINDELE(x_nonods+1), NLIST(x_nonods))
                    allocate (NOD_COLELE(20*TOTELE+500), INLIST(x_nonods))! Over-estimate the size of the COLELE array
                    ! Calculate node element list - moved from (I)FINPTS
                    CALL PHILNODELE(X_NONODS,NOD_FINDELE,NOD_COLELE, NCOLEL,SIZE(NOD_COLELE), &
                        TOTELE,NLOC,X_NDGLN, NLIST,INLIST)

                    CALL FINPTSSTORE(T_ALL,FEMT_ALL,USE_FEMT,NFIELD,NONODS,NLOC,NGI,TOTELE,NDGLNO, &
                        TUPWIND_ALL,FINDRM,COLM,NCOLM,NDIM, X_NDGLN,X_NONODS, X_ALL, XC_CV_ALL, &
                        N,NLX_ALL, WEIGHT, NOD_FINDELE,NOD_COLELE,NCOLEL, &
                        Mmat%limiters_ELEMATPSI,Mmat%limiters_ELEMATWEI,1, BOUND, use_reflect)

                    deallocate(NOD_FINDELE, NLIST, INLIST, NOD_COLELE)
                else
                    call GETSTOREELEWEI(T_ALL,NFIELD,NONODS,NLOC,TOTELE,NDGLNO, &
                     TUPWIND_ALL,FINDRM,COLM,NCOLM,BOUND,Mmat%limiters_ELEMATPSI,Mmat%limiters_ELEMATWEI)
                end if
                return

            END SUBROUTINE CALC_ANISOTROP_LIM_VALS2





            !> use the stored interpolation coeffs to caclulate MATPSI.
            !>     This sub finds the matrix values MATPSI for a given point on the
            !>     stencil
            SUBROUTINE GETSTOREELEWEI(PSI_ALL,NFIELD,NONODS,NLOC,TOTELE,NDGLNO, &
                &     MATPSI_ALL,FINDRM,COLM,NCOLM,BOUND,&
                &     ELEMATPSI,ELEMATWEI)
                IMPLICIT NONE
                REAL FRALINE
                LOGICAL BOUND
                PARAMETER(FRALINE=0.001)
                INTEGER, intent(in) :: NFIELD,NONODS,NLOC,TOTELE,NDGLNO(TOTELE*NLOC)
                REAL, DIMENSION(:,:), INTENT(IN) :: PSI_ALL
                INTEGER, INTENT(IN) :: NCOLM
                INTEGER, DIMENSION(:), INTENT(IN) :: FINDRM
                INTEGER, DIMENSION(:), INTENT(IN) :: COLM
                REAL, DIMENSION(:,:), INTENT(INOUT) :: MATPSI_ALL
                INTEGER, DIMENSION(:), INTENT(IN) :: ELEMATPSI
                REAL, DIMENSION(NCOLM*NLOC),  INTENT(IN) ::  ELEMATWEI
                !  LOCAL VARIABLES...
                INTEGER NOD,COUNT,ELEWIC,ILOC,INOD,IFIELD
                REAL RMATPSI
                REAL, DIMENSION(NFIELD, TOTELE)::MINPSI, MAXPSI

                if ( bound ) then!In theory no need to bound again...
                    CALL MINMAXELEWIC( PSI_ALL,NONODS,NLOC,TOTELE,NDGLNO, &
                        &     FINDRM,COLM,NCOLM,&
                        &     MINPSI,MAXPSI )
                end if
                do NOD = 1, NONODS
                    do COUNT=FINDRM(NOD),FINDRM(NOD+1)-1
                        IF(NOD.NE.COLM(COUNT)) THEN
                            ELEWIC = ELEMATPSI( COUNT )
                            DO IFIELD = 1, NFIELD
                                RMATPSI=0.0
                                DO ILOC = 1, NLOC
                                    INOD = NDGLNO( (ELEWIC-1)*NLOC + ILOC )
                                    RMATPSI = RMATPSI + ELEMATWEI( (COUNT-1)*NLOC+ILOC) * PSI_ALL(IFIELD,INOD)
                                END DO

                                RMATPSI   =PSI_ALL(IFIELD,NOD)   &
                                    +(1./FRALINE)*(RMATPSI   -PSI_ALL(IFIELD,NOD))

                                ! make locally bounded...
                                if ( bound ) then
                                    MATPSI_ALL(IFIELD, COUNT)   &
                                        =MAX(MIN(RMATPSI,   MAXPSI(IFIELD, ELEWIC)),   &
                                        &                            MINPSI(IFIELD, ELEWIC))
                                else
                                    MATPSI_ALL(IFIELD, COUNT)   =RMATPSI!In theory already bounded
                                end if
                            END DO
                        END IF
                    END DO
                END DO

                RETURN

            end subroutine getstoreelewei

            !> This sub calculates the max and min values of PSI in local vacinity of
            !> an element.
            SUBROUTINE MINMAXELEWIC(PSI_ALL,NONODS,NLOC,TOTELE,NDGLNO, &
                &     FINDRM,COLM,NCOLM,&
                &     MINPSI,MAXPSI)
                IMPLICIT NONE
                INTEGER, intent(in) :: NONODS,NLOC,TOTELE,NDGLNO(TOTELE*NLOC)
                REAL, DIMENSION(:,:), INTENT(IN) :: PSI_ALL
                INTEGER, INTENT(IN) :: NCOLM
                INTEGER, INTENT(IN) :: FINDRM(NONODS+1),COLM(NCOLM)
                !    REAL, INTENT(INOUT) :: MINPSI(TOTELE*NFIELD),MAXPSI(TOTELE*NFIELD)
                REAL, DIMENSION(:,:), INTENT(INOUT) :: MINPSI,MAXPSI
                !  LOCAL VARIABLES...
                INTEGER ELEWIC,ILOC
                INTEGER KNOD,COUNT2,JNOD

                MINPSI   =1.E+20
                MAXPSI   =-1.E+20
                ! find the max and min local to each element...
                DO ELEWIC=1,TOTELE! Was loop
                    DO ILOC=1,NLOC! Was loop
                        KNOD=NDGLNO((ELEWIC-1)*NLOC+ILOC)
                        ! Search around node KNOD for max and min PSI...
                        DO COUNT2 = FINDRM(KNOD), FINDRM(KNOD+1)-1
                            JNOD = COLM( COUNT2 )
                            !DO IFIELD = 1, NFIELD
                            MINPSI( :, ELEWIC )  &
                                = MIN( PSI_ALL(:, JNOD), MINPSI(:, ELEWIC) )
                            MAXPSI( :, ELEWIC )  &
                                = MAX( PSI_ALL(:, JNOD), MAXPSI(:, ELEWIC) )
                        END DO
                    END DO
                END DO

                RETURN

            end subroutine minmaxelewic

            !
            !
            !
            !
            !>     This sub finds the matrix values MATPSI for a given point on the
            !>     stencil
            !> IF IGETSTOR=1 then get ELEMATPSI,ELEMATWEI.
            SUBROUTINE FINPTSSTORE(PSI_ALL,FEMPSI_ALL,USE_FEMPSI,NFIELD,NONODS,NLOC,NGI,TOTELE,NDGLNO, &
                MATPSI_ALL,FINDRM,COLM,NCOLM,NDIM, &
                X_NDGLN,X_NONODS, &
                X_ALL, XC_CV_ALL, &
                N,NLX_ALL, WEIGHT,&
                !     work space...
                FINDELE,COLELE,NCOLEL,&
                ELEMATPSI,ELEMATWEI,IGETSTOR,&
                BOUND, REFLECT)
                IMPLICIT NONE
                LOGICAL BOUND,REFLECT
                ! IF REFLECT then use a reflection condition at boundary to
                ! do limiting.
                INTEGER, intent(in) :: NFIELD,NONODS,NLOC,NGI,TOTELE,NDIM,X_NONODS
                INTEGER, dimension(:),intent(in) :: NDGLNO
                REAL, dimension(:,:), intent(in) :: PSI_ALL
                REAL, dimension(:,:), intent(in) :: FEMPSI_ALL
                LOGICAL, intent(in) :: USE_FEMPSI
                INTEGER, intent(in) :: NCOLM,NCOLEL
                INTEGER, dimension(:), intent(in) :: FINDRM
                INTEGER, dimension(:),intent(in) :: COLM
                REAL, dimension(:,:), intent(inout) :: MATPSI_ALL
                INTEGER, dimension(:),  intent(in) :: X_NDGLN
                REAL, dimension(:,:), intent(in) :: X_ALL
                REAL, DIMENSION( :, : ), intent( in ) :: XC_CV_ALL
                REAL, dimension(:,:), intent(in) :: N!,NLX,NLY,NLZ
                REAL, dimension(:, :,:), intent(in) :: NLX_ALL!dimension(NDIM, NLOC,NGI)
                REAL, dimension(:), intent(in) :: WEIGHT!dimenson(NGI)
                !     work space...
                INTEGER, dimension(:),intent(in) :: FINDELE
                INTEGER, dimension(:),intent(in) :: COLELE
                INTEGER, intent(in) :: IGETSTOR
                INTEGER, dimension(:), intent(inout) :: ELEMATPSI
                REAL, dimension(:), intent(inout) :: ELEMATWEI
                ! ELEWIC is the element to do interpolation from
                ! LOCCORDSK contains the weights.
                !     Local variables...
                INTEGER NOD,COUNT,NODI,NODJ,ILOC,GI,ELE
                INTEGER ELEWIC,XNOD,XNODJ
                REAL LOCCORDSK(NLOC)
                REAL INVH,LENG
                !     work space...
                real :: VOLUME
                real, dimension(NGI) :: DETWEI, RA
                real, dimension (size(X_ALL,1)) :: NORMX1_ALL, X1_ALL, X2_ALL
                real, dimension(size(X_ALL,1), NLOC, NGI) :: NX_ALL
                real, dimension (size(X_ALL,1), NONODS) :: NORMX_ALL
                REAL, DIMENSION(NONODS)::MLUM
                REAL,  DIMENSION(NFIELD, TOTELE)::MINPSI, MAXPSI
                INTEGER, DIMENSION(NONODS)::NOD2XNOD

                ! Initialisation
                ELEMATPSI = 0
                ELEMATWEI = 0.0

                NORMX1_ALL=0.0
                IF(REFLECT) THEN
                    !     calculate normals...********************
                    NORMX_ALL = 0
                    MLUM(1:NONODS) = 0.0
                    DO ELE=1,TOTELE! Was loop
                        call DETNLXR( ELE, X_ALL, X_NDGLN, NLOC, NGI, &
                            N, NLX_ALL, WEIGHT, DETWEI, RA, VOLUME, .false., NX_ALL)
                        DO ILOC=1,NLOC! Was loop
                            NODI=NDGLNO((ELE-1)*NLOC+ILOC)
                            DO GI=1,NGI! Was loop
                                NORMX_ALL(:,NODI) = NORMX_ALL(:,NODI) + NX_ALL(:,ILOC,GI) * DETWEI(GI)
                                MLUM(NODI) =MLUM(NODI) +N(ILOC,GI) *DETWEI(GI)
                            END DO
                        END DO
                    END DO
                    !     Renormalise
                    DO NODI=1,NONODS! Was loop
                        INVH = SUM(ABS(NORMX_ALL(:,NODI)))/MLUM(NODI)

                        !          INVH=(ABS(NORMX_ALL(1,NODI))+ABS(NORMX_ALL(2,NODI))+ABS(NORMX_ALL(3,NODI)))&
                        !               &          /MLUM(NODI)
                        IF(INVH.GT.1.E-5) THEN
                            LENG = sqrt(dot_product(NORMX_ALL(:,NODI),NORMX_ALL(:,NODI)))
                            NORMX_ALL(:,NODI) = NORMX_ALL(:,NODI) / LENG
                        ELSE
                            NORMX_ALL(:,NODI) = 0.0
                        END IF
                    END DO
                ENDIF
                ! find the max and min local to each element...
                IF(BOUND) CALL MINMAXELEWIC(PSI_ALL,NONODS,NLOC,TOTELE,NDGLNO, &
                             FINDRM,COLM,NCOLM, MINPSI,MAXPSI)

                !
                !     Calculate node element list.

                DO ELE=1,TOTELE! Was loop
                    DO ILOC=1,NLOC! Was loop
                        NOD =NDGLNO((ELE-1)*NLOC+ILOC)
                        XNOD=X_NDGLN((ELE-1)*NLOC+ILOC)
                        NOD2XNOD(NOD)=XNOD
                    END DO
                END DO
                !

                MATPSI_ALL=0.
                DO NOD=1,NONODS! Was loop 10

                    XNOD=NOD2XNOD(NOD)
                    !
                    DO COUNT=FINDRM(NOD ),FINDRM(NOD+1)-1! Was loop 20

                        NODJ=COLM(COUNT)
                        XNODJ=NOD2XNOD(NODJ)
                        !
                        IF(NOD.NE.NODJ) THEN

                            IF(REFLECT) THEN
                                NORMX1_ALL = NORMX_ALL(:,NOD)
                            ENDIF
                            IF(NONODS.NE.X_NONODS) THEN ! Its a DG soln field...
                                X1_ALL = XC_CV_ALL(:,NOD)

                                X2_ALL = XC_CV_ALL(:, NODJ)
                            ELSE
                                X1_ALL = X_ALL(:,XNOD)
                                X2_ALL = X_ALL(:,XNODJ)
                            ENDIF
                            CALL MATPTSSTORE(MATPSI_ALL,COUNT,NFIELD,NOD,XNOD,&
                                PSI_ALL,FEMPSI_ALL,USE_FEMPSI,NONODS,X_NONODS,&
                                NLOC,TOTELE,X_NDGLN,NDGLNO,&
                                X1_ALL,X2_ALL,NORMX1_ALL,X_ALL,&
                                !     work space...
                                FINDELE,COLELE,NCOLEL, &
                                MINPSI,MAXPSI, &
                                ELEWIC,LOCCORDSK,BOUND,REFLECT,NDIM)
                            IF(IGETSTOR.EQ.1) THEN
                                ELEMATPSI(COUNT)=ELEWIC
                                DO ILOC=1,NLOC! Was loop
                                    ELEMATWEI((COUNT-1)*NLOC+ILOC)=LOCCORDSK(ILOC)
                                END DO
                            ENDIF
                        ENDIF

                    END DO ! Was loop 20
                END DO ! Was loop 10

                RETURN

            end subroutine finptsstore
            !
            !
            !
            !>     This sub calculates the value of PSI that would be at the
            !>     other side of the stencil if we had a linear variation and within
            !>     a single element.
            !> IF BOUND then make locally bounded.
            SUBROUTINE MATPTSSTORE(MATPSI_ALL,COUNT,NFIELD,NOD,XNOD,&
                PSI_ALL,FEMPSI_ALL,USE_FEMPSI,NONODS,X_NONODS,&
                NLOC,TOTELE,X_NDGLN,NDGLNO,&
                X1_ALL,&
                X2_ALL,&
                NORMX1_ALL,&
                X_ALL,&
                !     work space...
                FINDELE,COLELE,NCOLEL,&
                MINPSI,MAXPSI,  &
                ELEWIC,LOCCORDSK,BOUND,REFLECT,NDIM)
                IMPLICIT NONE
                REAL INFINY,FRALINE2
                LOGICAL, intent(in) :: REFLECT
                ! IF REFLECT then use a reflection condition at boundary to
                ! do limiting.
                PARAMETER(INFINY=1.E+20,FRALINE2=0.001)
                LOGICAL, intent(in) :: BOUND
                INTEGER, intent(in) :: COUNT,NFIELD,NOD,XNOD,NONODS,X_NONODS,NLOC,TOTELE,NDIM
                REAL, dimension(:,:), intent(in) :: PSI_ALL
                REAL, dimension(:,:), intent(in) :: FEMPSI_ALL
                LOGICAL, intent(in) :: USE_FEMPSI
                REAL, dimension(:,:), intent(inout) :: MATPSI_ALL
                INTEGER, intent(in) :: X_NDGLN(NLOC*TOTELE),NDGLNO(NLOC*TOTELE)
                !      REAL, intent(in) :: X1,Y1,Z1,X2,Y2,Z2,NORMX1,NORMY1,NORMZ1
                real, dimension(:) :: X1_ALL, X2_ALL, NORMX1_ALL!dimension(NDIM)
                REAL, dimension(:,:), intent(in) :: X_ALL
                INTEGER, intent(in) :: NCOLEL
                INTEGER, intent(in) :: FINDELE(X_NONODS+1),COLELE(NCOLEL)
                !      REAL, intent(in) :: MINPSI(TOTELE*NFIELD),MAXPSI(TOTELE*NFIELD)
                REAL, DIMENSION(:, :), intent(in) :: MINPSI,MAXPSI
                INTEGER, intent(inout) :: ELEWIC
                REAL, intent(inout) :: LOCCORDSK(NLOC)
                !
                !     Local variables...
                REAL, dimension(4):: LOCCORDS
                INTEGER , dimension(4) :: LOCNODS,LOCNODSK
                INTEGER, dimension(4) :: NLOCNODS,NLOCNODSK
                INTEGER :: ELE,ILOC,IFIELD,COUNT2
                REAL :: MINCOR,MINCORK,RSUM
                REAL :: DIST12,RN,RMATPSI
                REAL :: FRALINE
                LOGICAL IS_DG
                !The dimension of the variables below should be NDIM, however, due to cross products
                !we need three dimensions
                REAL, dimension(3) ::  XC_ALL, VX_ALL, REFX_ALL, REFX2_ALL, T2X_ALL, T1X_ALL, AUXNORMX1_ALL


                IS_DG=NONODS.NE.X_NONODS
                !
                FRALINE=FRALINE2
                IF(IS_DG) FRALINE=1.0
                XC_ALL = 0.
                XC_ALL(1:NDIM) = X1_ALL - FRALINE*(X2_ALL-X1_ALL)

                IF(REFLECT) THEN
                    IF(SUM(ABS(NORMX1_ALL)).NE.0.0) THEN
                        !  if (XC,YC,ZC) is outside the domain
                        !     The rotation matrix in 3-D is R=
                        !     NX    NY    NZ
                        !     T1X   T1Y   T1Z
                        !     T2X   T2Y   T2Z
                        !
                        VX_ALL = 0.
                        VX_ALL(1:NDIM) = X1_ALL - X2_ALL
                        !
                        AUXNORMX1_ALL = 0.
                        AUXNORMX1_ALL(1:NDIM) = NORMX1_ALL
                        CALL XPROD(T2X_ALL, AUXNORMX1_ALL, VX_ALL)
                        !
                        !DIST12=SQRT((X1-X2)**2+(Y1-Y2)**2+(Z1-Z2)**2)
                        DIST12 = SQRT(DOT_PRODUCT(X1_ALL-X2_ALL,X1_ALL-X2_ALL))
                        RN = SQRT(DOT_PRODUCT(T2X_ALL,T2X_ALL))
                        IF(RN.LT.(1.E-5)*DIST12) THEN
                            !     Simply have VX,VY,VZ going in the opposite direction...
                            XC_ALL(1:NDIM) = X1_ALL - VX_ALL(1:NDIM)*FRALINE
                        ELSE
                            T2X_ALL = T2X_ALL/RN
                            !     T1=Nx (-T2)
                            CALL XPROD(T1X_ALL, AUXNORMX1_ALL, -T2X_ALL)
                            !
                            REFX2_ALL(1) = SUM(NORMX1_ALL(1:NDIM)*VX_ALL(1:NDIM))
                            REFX2_ALL(2) = SUM(T1X_ALL(1:NDIM)*VX_ALL(1:NDIM))


                            !     Reflect...
                            REFX2_ALL(1) = - REFX2_ALL(1)
                            !     MAP BACK USING R^T

                            !     (REFX,REFY,REFZ) is the reflected direction...
                            REFX_ALL(1) =  NORMX1_ALL(1) * REFX2_ALL(1) + T1X_ALL(1) * REFX2_ALL(2)
                            REFX_ALL(2) =  NORMX1_ALL(2) * REFX2_ALL(1) + T1X_ALL(2) * REFX2_ALL(2)
                            IF (NDIM==3) THEN
                                !SOME MORE THINGS NEED TO BE ADDED
                                REFX2_ALL(3) = SUM(T2X_ALL(:)*VX_ALL)

                                REFX_ALL(1) = REFX_ALL(1) + T2X_ALL(1) * REFX2_ALL(3)
                                REFX_ALL(2) = REFX_ALL(2) + T2X_ALL(2) * REFX2_ALL(3)
                                REFX_ALL(3) =  NORMX1_ALL(3) * REFX2_ALL(1) + T1X_ALL(3) * REFX2_ALL(2)+ T2X_ALL(3) * REFX2_ALL(3)
                            END IF

                            XC_ALL(1:NDIM) = X1_ALL(1:NDIM) + REFX_ALL(1:NDIM)*FRALINE
                        ENDIF

                    ENDIF
                ENDIF
                !
                MINCORK=-INFINY
                !
                DO COUNT2=FINDELE(XNOD),FINDELE(XNOD+1)-1! Was loop 10
                    ELE=COLELE(COUNT2)
                    !
                    NLOCNODS(1)=NDGLNO((ELE-1)*NLOC+1)
                    NLOCNODS(2)=NDGLNO((ELE-1)*NLOC+2)
                    NLOCNODS(3)=NDGLNO((ELE-1)*NLOC+3)

                    !
                    LOCNODS(1)=X_NDGLN((ELE-1)*NLOC+1)
                    LOCNODS(2)=X_NDGLN((ELE-1)*NLOC+2)
                    LOCNODS(3)=X_NDGLN((ELE-1)*NLOC+3)
                    !
                    ! Calculate the local coord but with 4th point replaced by INOD...
                    ! Find local coords LOCCORDS of point INOD corresponding to these nodes LOCNODS...

                    IF (NDIM==3) THEN
                        !Two coordinates missing if 3D
                        NLOCNODS(4)=NDGLNO((ELE-1)*NLOC+4)
                        LOCNODS(4)=X_NDGLN((ELE-1)*NLOC+4)

                        CALL TRILOCCORDS(XC_ALL(1),XC_ALL(2),XC_ALL(3), &
                            LOCCORDS(1),LOCCORDS(2),LOCCORDS(3),LOCCORDS(4),&
                            !     The 4 corners of the tet...
                            X_ALL(1,LOCNODS(1)),X_ALL(2,LOCNODS(1)),X_ALL(3,LOCNODS(1)),&
                            X_ALL(1,LOCNODS(2)),X_ALL(2,LOCNODS(2)),X_ALL(3,LOCNODS(2)),&
                            X_ALL(1,LOCNODS(3)),X_ALL(2,LOCNODS(3)),X_ALL(3,LOCNODS(3)),&
                            X_ALL(1,LOCNODS(4)),X_ALL(2,LOCNODS(4)),X_ALL(3,LOCNODS(4)) )
                    ELSE
                        CALL TRILOCCORDS2D(XC_ALL(1),XC_ALL(2), &
                            LOCCORDS(1),LOCCORDS(2),LOCCORDS(3),&
                            !     The 3 corners of the tri...
                            X_ALL(1,LOCNODS(1)),X_ALL(2,LOCNODS(1)),&
                            X_ALL(1,LOCNODS(2)),X_ALL(2,LOCNODS(2)),&
                            X_ALL(1,LOCNODS(3)),X_ALL(2,LOCNODS(3)) )
                    END IF

                    MINCOR=MINVAL( LOCCORDS(1:NLOC) )

                    IF(MINCOR.GT.MINCORK) THEN
                        MINCORK=MINCOR
                        DO ILOC=1,NLOC! Was loop
                            LOCCORDSK(ILOC)=LOCCORDS(ILOC)
                            LOCNODSK(ILOC)=LOCNODS(ILOC)
                            NLOCNODSK(ILOC)=NLOCNODS(ILOC)
                        END DO
                        ELEWIC=ELE
                    ENDIF
                END DO ! Was loop 10
                !        stop 677


                !     Set all the negative basis to zero and re-normalise
                !     to put on the face of an element...
                RSUM=0.0
                DO ILOC=1,NLOC! Was loop
                    LOCCORDSK(ILOC)=MAX(0.0,LOCCORDSK(ILOC))
                    RSUM=RSUM+LOCCORDSK(ILOC)
                END DO
                IF(RSUM.LT.1.E-5) THEN ! Just in case RSUM=0.0
                    LOCCORDSK(1:NLOC)=1.0/REAL(NLOC)
                ELSE
                    DO ILOC=1,NLOC! Was loop
                        LOCCORDSK(ILOC)=LOCCORDSK(ILOC)/RSUM
                    END DO
                ENDIF
                DO IFIELD=1,NFIELD
                    RMATPSI=0.0
                    DO ILOC=1,NLOC! Was loop
                        IF(USE_FEMPSI) THEN
                            RMATPSI   =RMATPSI  +LOCCORDSK(ILOC)*FEMPSI_ALL(IFIELD,NLOCNODSK(ILOC))
                        ELSE
                            RMATPSI   =RMATPSI  +LOCCORDSK(ILOC)*PSI_ALL(IFIELD, NLOCNODSK(ILOC))
                        ENDIF
                    END DO
                    !     Exaduate difference by a factor of 1/FRALINE.
                    IF(USE_FEMPSI) THEN
                        RMATPSI   = FEMPSI_ALL(IFIELD,  NOD )  &
                            + (1./FRALINE) * ( RMATPSI - FEMPSI_ALL( IFIELD, NOD) )
                    ELSE
                        RMATPSI   = PSI_ALL( IFIELD, NOD )  &
                            + (1./FRALINE) * ( RMATPSI - PSI_ALL(IFIELD,  NOD) )
                    ENDIF

                    !     Now correct to make sure that we get a bounded soln...
                    IF(BOUND) THEN
                        RMATPSI   =MAX(MIN(RMATPSI,   MAXPSI(IFIELD, ELEWIC)),   MINPSI(IFIELD, ELEWIC))
                    ENDIF
                    MATPSI_ALL(IFIELD, COUNT)   =RMATPSI
                END DO
                !
                RETURN

            end subroutine matptsstore
            !
            !
            !

            !> This sub calculates the node to element list FINDELE,COLELE
            !>
            !> Note NLIST and INLIST are only used locally but are passed
            !> down from parent routine where they are dynamically allocated.
            !>
            !> INPUTS:
            !> ------
            !> NDGLNO  - List of global node numbers
            !>
            !> OUTPUTS:
            !> -------
            !> COLELE  - This is a list of the element numbers that each node
            !>           belongs to.  So it lists all elements for node 1, then
            !>           all elements for node 2, and so on...
            !> FINDELE - is the pointer to the place in COLELE that gives the
            !>           first element associated with a given global node
            !>
            !> Called from subroutines IFINPTS and FINPTS, which are
            !> subroutines of CONSTRUCT_ADVECTION_DIFFUSION_CV
            !>
            SUBROUTINE PHILNODELE(NONODS,FINDELE,COLELE, &
                NCOLEL,MXNCOLEL, &
                TOTELE,NLOC,NDGLNO, &
                NLIST,INLIST)
                IMPLICIT NONE
                integer, intent( in ) :: NONODS,MXNCOLEL,TOTELE,NLOC
                integer, intent( inout ) :: NCOLEL
                integer, dimension( : ), intent( inout ) :: FINDELE
                integer, dimension( : ), intent( inout ) :: COLELE
                integer, dimension( : ), intent( in ) :: NDGLNO
                integer, dimension( : ), intent( inout ) :: NLIST,INLIST
                !     Local variables...
                INTEGER NOD,ELE,ILOC,COUNT, INOD

                ! Initialisation
                NLIST = 0
                INLIST = 0
                FINDELE = 0
                COLELE = 0

                ! NLIST is the number of elements each node belongs to...
                do ELE=1,TOTELE! Was loop
                    do ILOC=1,NLOC! Was loop
                        INOD=NDGLNO((ELE-1)*NLOC+ILOC)
                        NLIST(INOD)=NLIST(INOD)+1
                    END DO
                END DO
                !  stop 771

                ! FINDELE is a pointer to the first element
                ! associated with a given global node (NOD)
                COUNT=0
                do NOD=1,NONODS! Was loop
                    FINDELE(NOD)=COUNT+1
                    COUNT=COUNT+NLIST(NOD)
                END DO
                FINDELE(NONODS+1)=COUNT+1
                NCOLEL=COUNT

                ! COLELE is a list of the element numbers each node belongs
                ! to stored in the order of the global nodes...
                ! INLIST is the element number the node belongs to.
                DO ELE=1,TOTELE! Was loop
                    DO ILOC=1,NLOC! Was loop
                        INOD=NDGLNO((ELE-1)*NLOC+ILOC)
                        INLIST(INOD)=INLIST(INOD)+1
                        IF (FINDELE(INOD)-1+INLIST(INOD).GT.MXNCOLEL) THEN
                            STOP 'COLELE ARRAY OUT OF BOUNDS--SUB:PHILNODELE'
                        ENDIF
                        COLELE(FINDELE(INOD)-1+INLIST(INOD))=ELE
                    END DO
                END DO
                RETURN

            end subroutine philnodele


            !> convert quadratic element into a series of linear elements...
            subroutine conv_quad_to_lin_tri_tet( ndgln_p2top1, nloc_lin, cv_nloc, sub_lin_totele )
                integer, intent( in ) :: nloc_lin, cv_nloc, sub_lin_totele
                integer, intent( inout ) :: ndgln_p2top1(sub_lin_totele*nloc_lin)
                ! local variables...
                integer :: sub_ele

                if(cv_nloc==6) then ! quadratic triangle...
                    sub_ele = 1
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 1 ) = 1
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 2 ) = 2
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 3 ) = 4

                    sub_ele = 2
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 1 ) = 2
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 2 ) = 4
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 3 ) = 5

                    sub_ele = 3
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 1 ) = 2
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 2 ) = 3
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 3 ) = 5

                    sub_ele = 4
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 1 ) = 4
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 2 ) = 5
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 3 ) = 6

                else if(cv_nloc==10) then ! quadratic triangle...

                    sub_ele = 1
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 1 ) = 7
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 2 ) = 8
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 3 ) = 9
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 4 ) = 10

                    sub_ele = 2
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 1 ) = 1
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 2 ) = 2
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 3 ) = 4
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 4 ) = 7

                    sub_ele = 3
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 1 ) = 2
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 2 ) = 7
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 3 ) = 8
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 4 ) = 4

                    sub_ele = 4
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 1 ) = 2
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 2 ) = 3
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 3 ) = 4
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 4 ) = 8

                    sub_ele = 5
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 1 ) = 3
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 2 ) = 5
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 3 ) = 4
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 4 ) = 8

                    sub_ele = 6
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 1 ) = 4
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 2 ) = 5
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 3 ) = 9
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 4 ) = 8

                    sub_ele = 7
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 1 ) = 5
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 2 ) = 6
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 3 ) = 4
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 4 ) = 9

                    sub_ele = 8
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 1 ) = 7
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 2 ) = 9
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 3 ) = 8
                    ndgln_p2top1( ( sub_ele - 1 ) * nloc_lin + 4 ) = 4

                else
                    ewrite(3,*) 'not a viable option for calc_sub_lin_tri_tet'
                end if

                return

            end subroutine conv_quad_to_lin_tri_tet

    END SUBROUTINE CALC_ANISOTROP_LIM

    !
    !sprint_to_do!think about this
    Subroutine TRILOCCORDS(Xp,Yp,Zp, &
        N1, N2, N3, N4, &
        X1,Y1,Z1, &
        X2,Y2,Z2, &
        X3,Y3,Z3, &
        X4,Y4,Z4  )

        IMPLICIT NONE
        Real Xp, Yp, Zp

        Real N1, N2, N3, N4

        Real X1,Y1,Z1
        Real X2,Y2,Z2
        Real X3,Y3,Z3
        Real X4,Y4,Z4

        Real Volume

        !     calculate element volume...

        Volume = TetVolume(X1, Y1, Z1, &
            X2, Y2, Z2, &
            X3, Y3, Z3, &
            X4, Y4, Z4)

        Volume = Volume /6.0


        !     vol coords...

        N1 = TetVolume(Xp, Yp, Zp, &
            X2, Y2, Z2, &
            X3, Y3, Z3, &
            X4, Y4, Z4)

        N1 = N1/(6.0*Volume)



        N2 = TetVolume(X1, Y1, Z1, &
            Xp, Yp, Zp, &
            X3, Y3, Z3, &
            X4, Y4, Z4)

        N2 = N2/(6.0*Volume)



        N3 = TetVolume(X1, Y1, Z1, &
            X2, Y2, Z2, &
            Xp, Yp, Zp, &
            X4, Y4, Z4)

        N3 = N3/(6.0*Volume)


        N4 = TetVolume(X1, Y1, Z1, &
            X2, Y2, Z2, &
            X3, Y3, Z3, &
            Xp, Yp, Zp)

        N4 = N4/(6.0*Volume)


        Return

    end subroutine triloccords

    !
    !
    !
    !sprint_to_do!think about this
    Subroutine TRILOCCORDS2D(Xp,Yp, &
        &     N1, N2, N3,  &
        X1,Y1, &
        X2,Y2, &
        X3,Y3 )

        IMPLICIT NONE
        Real Xp,Yp, &
            N1, N2, N3,  &
            X1,Y1, &
            X2,Y2, &
            X3,Y3

        Real AREA

        AREA = TRIAREAF_SIGN( X1, Y1, X2, Y2, X3, Y3)
        !     area coords...

        N1 = TRIAREAF_SIGN(Xp, Yp,  &
            &     X2, Y2,  &
            &     X3, Y3 )

        N1 = N1/AREA



        N2 = TRIAREAF_SIGN(X1, Y1, &
            &     Xp, Yp,  &
            &     X3, Y3 )

        N2 = N2/AREA



        N3 = TRIAREAF_SIGN(X1, Y1,  &
            &     X2, Y2,  &
            &     Xp, Yp )

        N3 = N3/AREA


        Return

    end subroutine triloccords2d


    !>Detects whether the element has a shockfront or not
    logical function shock_front_in_ele(ele, Mdims, sat, ndgln, Imble_frac)
        implicit none
        integer :: ele
        type(multi_dimensions), intent(in) :: Mdims
        real, dimension(:,:), intent(in) :: sat !(saturations of an element)
        real, dimension(:), intent(in) ::Imble_frac
        type(multi_ndgln), intent(in) :: ndgln
        !Local variables
        integer :: iphase, cv_iloc
        real :: minival, maxival, aux
        real, parameter :: tol = 0.05!Shock fronts smaller than this are unlikely to require extra handling

        minival = 10.; maxival = 0.
        do cv_iloc = 1, Mdims%cv_nloc
            do iphase = 1, mdims%nphase - 1
                aux = sat(iphase, ndgln%cv((ELE-1)*Mdims%cv_nloc+cv_iloc)) - Imble_frac(iphase)
                minival = min(aux, minival)
                maxival = max(aux, maxival)
            end do
        end do

        shock_front_in_ele = minival < tol .and. (maxival-minival) > tol

    end function shock_front_in_ele

    !>@brief: In this method we assemble and solve the Laplacian system using at least P1 elements
    !> The equation solved is the following: Div sigma Grad X = - SUM (Div K Grad F) with Neuman BCs = 0
    !> where K and F are passed down as a vector. Therefore for n entries the SUM will be performed over n fields
    !> Example: F = (3, nphase, cv_nonods) would include three terms in the RHS and the same for K
    !> If harmonic average then we perform the harmonic average of sigma and K
    !> IMPORTANT: This subroutine requires the PHsparsity to be generated
    !> Note that this method solves considering FE fields. If using CV you may incur in an small error.
    !>@param Mdims Data type storing all the dimensions describing the mesh, fields, nodes, etc
    !>@param  packed_state Linked list containing all the fields used by IC-FERST, memory partially shared with state
    !>@param  ndgln Global to local variables
    !>@param  Mmat Matrices for ICFERST
    !>@param  Mspars Sparsity of the matrices
    !>@param  CV_funs Shape functions for the CV mesh
    !>@param  CV_GIdims Gauss integration numbers for CV fields
    !>@param Sigma_field Coefficient multipliying the left-hand side term
    !>@param Solution Solution field of type scalar_field, required to ensure consistency
    !>@param K_fields Coefficients multipliying the RHS terms
    !>@param F_fields RHS fierlds
    !>@param intface_val_type  0 = no interpolation; 1 Harmonic mean; !20 for SP solver, harmonic mean considering charge; negative normal mean

    subroutine generate_Laplacian_system( Mdims, packed_state, ndgln, Mmat, Mspars, CV_funs, CV_GIdims, Sigma_field, &
      Solution, K_fields, F_fields, intface_val_type)
      implicit none

      type(multi_dimensions), intent( in ) :: Mdims
      type( state_type ), intent( inout ) :: packed_state
      type(multi_ndgln), intent(in) :: ndgln
      integer, intent(in) :: intface_val_type! 0 = no interpolation; 1 Harmonic mean; !20 for SP solver, harmonic mean considering charge; negative normal mean
      real, dimension(:,:), intent(in) :: Sigma_field
      real, dimension(:,:,:), intent(in) :: K_fields, F_fields
      type( scalar_field ), intent(inout) :: Solution
      type(multi_shape_funs), intent(inout) :: CV_funs
      type(multi_sparsities), intent(in) :: Mspars
      type (multi_matrices), intent(inout) :: Mmat
      type(multi_GI_dimensions), intent(in) :: CV_GIdims
      ! local variables...
      logical :: INTEGRAT_AT_GI, skip, on_domain_boundary
      logical :: DISTCONTINUOUS_METHOD = .false.!For the time being this subroutine only works for continuous fields
      integer :: nb, ele, ele2, ele3, sele, cv_siloc, i, local_phases, CV_NODK, cv_kloc,&
      cv_iloc, cv_jloc, cv_nodi, cv_nodj, iphase, GCOUNT, GI, x_nodi, x_nodj, cv_xloc
      real :: HDC, HDLi, HDLj
      type( vector_field ), pointer :: X_ALL, XC_CV_ALL
      LOGICAL, DIMENSION( Mdims%x_nonods ) :: X_SHARE
      integer, dimension (Mdims%cv_nloc) ::CV_OTHER_LOC
      integer, dimension (Mdims%cv_snloc) :: CV_SLOC2LOC
      integer, dimension (Mdims%u_nloc) ::U_OTHER_LOC
      integer, dimension (Mdims%u_snloc) :: U_SLOC2LOC
      integer, dimension (Mdims%mat_nloc) ::MAT_OTHER_LOC
      type(csr_sparsity), pointer :: sparsity
      real, dimension(Mdims%ndim) :: GI_coordinate
      integer, dimension(:), pointer :: neighbours
      REAL, DIMENSION( Mdims%ndim, CV_GIdims%scvngi ) :: CVNORMX_ALL
    !   INTEGER, DIMENSION( CV_GIdims%nface, Mdims%totele ) :: FACE_ELE
      !Variables to reduce communications with PETSc when assembling the matrix
      real, dimension(size(F_fields,2)) :: LOC_CV_RHS_I, LOC_CV_RHS_J, LOC_MAT_II, LOC_MAT_JJ, LOC_MAT_IJ, LOC_MAT_JI
      !###Variables for shape function calculation###
      type (multi_dev_shape_funs) :: SdevFuns
      !Local diffusion coefficients
      real, dimension(size(F_fields,2)):: SIGMA_DIFF_COEF_DIVDX
      real, dimension(size(F_fields,1), size(F_fields,2)):: DIFF_COEF_DIVDX
      !Set the number of phases from F_fields
      local_phases = size(F_fields,2)
      !Retrieve node coordinates
      X_ALL => extract_vector_field( packed_state, "PressureCoordinate" )
      !Retrieve CV volume and CV centres
      ! MASS_CV=>extract_vector_field(packed_state,"CVIntegral")
      XC_CV_ALL=>extract_vector_field(packed_state,"CVBarycentre")
      !Allocate matrix and RHS
      sparsity=>extract_csr_sparsity(packed_state,"ACVSparsity")
      call allocate(Mmat%CV_RHS,local_phases,Solution%mesh,"RHS")
      call allocate(Mmat%petsc_ACV,sparsity,[local_phases,local_phases],"ACV_INTENERGE")
      call zero(Mmat%petsc_ACV); Mmat%CV_RHS%val = 0.0

      !Allocate derivatives of the shape functions
      call allocate_multi_dev_shape_funs(CV_funs%scvfenlx_all, CV_funs%sufenlx_all, SdevFuns)

      !Obtain elements surrounding an element (FACE_ELE) only if it is not stored yet
      if (.not. associated(Mmat%FACE_ELE)) then
        allocate(Mmat%FACE_ELE(CV_GIdims%nface, Mdims%totele))
        Mmat%FACE_ELE = 0.
        CALL CALC_FACE_ELE( Mmat%FACE_ELE, Mdims%totele, Mdims%stotel, CV_GIdims%nface, &
        Mspars%ELE%fin, Mspars%ELE%col, Mdims%cv_nloc, Mdims%cv_snloc, Mdims%cv_nonods, ndgln%cv, ndgln%suf_cv, &
        CV_funs%cv_sloclist, Mdims%x_nloc, ndgln%x )
      end if
      Loop_Elements: do ele = 1, Mdims%totele
        if (IsParallel()) then
          if (.not. assemble_ele(solution,ele)) then
            skip=.true.
            neighbours=>ele_neigh(solution,ele)
            do nb=1,size(neighbours)
              if (neighbours(nb)<=0) cycle
              if (assemble_ele(solution,neighbours(nb))) then
                skip=.false.
                exit
              end if
            end do
            if (skip) cycle
          end if
        end if

        DO CV_KLOC = 1, Mdims%cv_nloc
          CV_NODK = ndgln%cv( ( ELE - 1 ) * Mdims%cv_nloc + CV_KLOC )
          Loop_CV_ILOC: DO CV_ILOC = 1, Mdims%cv_nloc ! Loop over the nodes of the element
            ! Global node number of the local node
            CV_NODI = ndgln%cv( ( ELE - 1 ) * Mdims%cv_nloc + CV_ILOC )
            X_NODI = ndgln%x( ( ELE - 1 ) * Mdims%x_nloc  + CV_ILOC )
            ! MAT_NODI = ndgln%mat( ( ELE - 1 ) * Mdims%cv_nloc + CV_ILOC )
            ! Loop over quadrature (gauss) points in ELE neighbouring ILOC
            Loop_GCOUNT: DO GCOUNT = CV_funs%findgpts( CV_ILOC ), CV_funs%findgpts( CV_ILOC + 1 ) - 1
              ! CV_funs%colgpts stores the local Gauss-point number in the ELE
              GI = CV_funs%colgpts( GCOUNT )
              ! Get the neighbouring node for node ILOC and Gauss point GI
              CV_JLOC = CV_funs%cv_neiloc( CV_ILOC, GI )
              ELE2 = 0; SELE = 0; CV_SILOC=0
              INTEGRAT_AT_GI = .TRUE.
              U_OTHER_LOC=0; CV_OTHER_LOC=0
              Conditional_CheckingNeighbourhood: IF ( CV_JLOC == -1 ) THEN
                ! We are on the boundary or next to another element.  Determine CV_OTHER_LOC
                ! CV_funs%cvfem_on_face(CV_KLOC,GI)=.TRUE. if CV_KLOC is on the face that GI is centred on.
                ! Look for these nodes on the other elements.
                CALL FIND_OTHER_SIDE( CV_OTHER_LOC, Mdims%cv_nloc, U_OTHER_LOC, Mdims%u_nloc, &
                MAT_OTHER_LOC, INTEGRAT_AT_GI, &
                Mdims%x_nloc, Mdims%xu_nloc, ndgln%x, ndgln%xu, &
                Mdims%cv_snloc, CV_funs%cvfem_on_face( :, GI ), X_SHARE, ELE, ELE2,  &
                Mspars%ELE%fin, Mspars%ELE%col, DISTCONTINUOUS_METHOD )

                IF ( INTEGRAT_AT_GI ) THEN
                  CV_JLOC = CV_OTHER_LOC( CV_ILOC )
                  SELE = 0
                  ELE3=0
                  IF ( CV_JLOC == 0 ) THEN ! We are on the boundary of the domain or subdomain
                    CV_JLOC = CV_ILOC
                    ! Calculate SELE, CV_SILOC, U_SLOC2LOC, CV_SLOC2LOC
                    CALL CALC_SELE( ELE, ELE3, SELE, CV_SILOC, CV_ILOC, U_SLOC2LOC, CV_SLOC2LOC, &
                    mmat%FACE_ELE, GI, CV_funs, Mdims, CV_GIdims,&
                    ndgln%cv, ndgln%u, ndgln%suf_cv, ndgln%suf_u )
                  END IF
                  INTEGRAT_AT_GI = .NOT.( (ELE==ELE2) .AND. (SELE==0) )
                END IF
              END IF Conditional_CheckingNeighbourhood
              !Avoid integrating across the middle of a CV on the boundaries of elements
              !For disconditnuous pressure this is always true
              Conditional_integration: IF ( INTEGRAT_AT_GI ) THEN
                on_domain_boundary = ( SELE /= 0 )
                CV_NODJ = ndgln%cv( ( ELE - 1 )  * Mdims%cv_nloc + CV_JLOC )
                X_NODJ = ndgln%x( ( ELE - 1 )  * Mdims%cv_nloc + CV_JLOC )

                if(CV_NODJ > CV_NODI) then
                  !Compute SdevFuns%DETWEI and CVNORMX_ALL
                  CALL SCVDETNX( Mdims, ndgln, X_ALL%val, CV_funs, CV_GIdims, on_domain_boundary, .false., &!NOT FULLY DG FOR THIS METHOD
                  ELE, GI, SdevFuns%DETWEI, CVNORMX_ALL, XC_CV_ALL%val( :, CV_NODI ), X_NODI, X_NODJ)
                  ! Obtain the CV discretised advection/diffusion equations
                  IF(.not. on_domain_boundary) THEN
                    GI_coordinate = 0.
                    !Obtain the coordinate at the edge between both CVs using shape functions
                    do cv_xloc = 1, Mdims%x_nloc
                      GI_coordinate = GI_coordinate + CV_funs%scvfen( cv_xloc , GI ) * X_ALL%val(:,ndgln%x((ELE-1) * Mdims%x_nloc  + cv_xloc ))
                    end do
                    !Distance from i node to edge!
                    HDLi = SQRT( SUM( (XC_CV_ALL%val(:,CV_NODI)-GI_coordinate)**2) )
                    ! Compute the distance HDC between the nodes either side of the CV face
                    HDC = SQRT( SUM( (XC_CV_ALL%val(:,CV_NODI)-XC_CV_ALL%val(:,CV_NODJ))**2) )
                    !Distance from j node to edge
                    HDLj = SQRT( SUM( (XC_CV_ALL%val(:,CV_NODJ)-GI_coordinate)**2) )
                    do iphase = 1, local_phases
                      do i = 1, size(K_fields,1)
                        DIFF_COEF_DIVDX(i, iphase) = get_DIFF_COEF_DIVDX(2*intface_val_type, HDC, HDLi, HDLj, K_fields(i, iphase, cv_nodi), K_fields(i, iphase, cv_nodj)&
                        ,Sigma_field(iphase, cv_nodi), Sigma_field(iphase, cv_nodj))
                      end do
                      SIGMA_DIFF_COEF_DIVDX(iphase) = get_DIFF_COEF_DIVDX(intface_val_type, HDC, HDLi, HDLj, Sigma_field(iphase, cv_nodi), Sigma_field(iphase, cv_nodj))
                    end do
                  else
                    DIFF_COEF_DIVDX = 0
                    SIGMA_DIFF_COEF_DIVDX = 0.
                  ENDIF
                  LOC_CV_RHS_I=0.0; LOC_MAT_II =0.
                  LOC_CV_RHS_J=0.0; LOC_MAT_JJ =0.
                  LOC_MAT_IJ = 0.0; LOC_MAT_JI =0.
                  !Assemble
                  do iphase = 1, local_phases
                    LOC_MAT_IJ(iphase) = LOC_MAT_IJ(iphase) - SdevFuns%DETWEI( GI ) * SIGMA_DIFF_COEF_DIVDX(iphase)
                    !Assemble off-diagonal
                    LOC_MAT_JI(iphase) = LOC_MAT_JI(iphase) - SdevFuns%DETWEI( GI ) * SIGMA_DIFF_COEF_DIVDX(iphase)
                    !Assemble diagonal of the matrix of node cv_nodi
                    LOC_MAT_II(iphase) = LOC_MAT_II(iphase) + SdevFuns%DETWEI( GI ) * SIGMA_DIFF_COEF_DIVDX(iphase)
                    !Assemble diagonal of the matrix of node cv_nodj
                    LOC_MAT_JJ(iphase) = LOC_MAT_JJ(iphase) + SdevFuns%DETWEI( GI ) * SIGMA_DIFF_COEF_DIVDX(iphase)
                    ! Fill up RHS
                    do i = 1, size(K_fields,1)
                      LOC_CV_RHS_I(iphase) =  LOC_CV_RHS_I(iphase) - SdevFuns%DETWEI(GI) * DIFF_COEF_DIVDX(i, iphase) * &
                      (F_fields(i, iphase, cv_nodj) - F_fields(i, iphase, cv_nodi))
                      LOC_CV_RHS_J(iphase) =  LOC_CV_RHS_J(iphase) - SdevFuns%DETWEI(GI) * DIFF_COEF_DIVDX(i, iphase) * &
                      (F_fields(i, iphase, cv_nodi) - F_fields(i, iphase, cv_nodj))
                    end do
                  end do

                  do iphase = 1, local_phases
                    !For the RHS collapsing to assemble into phase 1 can be done just here
                    call addto(Mmat%CV_RHS,iphase, CV_NODI,LOC_CV_RHS_I(iphase))
                    call addto(Mmat%CV_RHS,iphase, CV_NODJ,LOC_CV_RHS_J(iphase))
                    !Introduce the information into the petsc_ACV matrix
                    call addto(Mmat%petsc_ACV,iphase,iphase,cv_nodi,cv_nodi, LOC_MAT_II(iphase) )
                    call addto(Mmat%petsc_ACV,iphase,iphase,cv_nodj,cv_nodj, LOC_MAT_JJ(iphase) )
                    call addto(Mmat%petsc_ACV,iphase,iphase,cv_nodi,cv_nodj, LOC_MAT_IJ(iphase) )
                    call addto(Mmat%petsc_ACV,iphase,iphase,cv_nodj,cv_nodi, LOC_MAT_JI(iphase) )
                  end do
                END IF
              END IF Conditional_integration
            END DO Loop_GCOUNT
          END DO Loop_CV_ILOC
        end do
      END DO Loop_Elements
      call deallocate_multi_dev_shape_funs(SdevFuns)

    contains
      !>@brief: Computes the effective value of K or sigma. at the interface between CVs
      !> Based on the intface_type integer:
      !> 0 = no interpolation; 1 Harmonic mean; !20 for SelfPotential solver, harmonic mean considering charge; negative normal mean
      real function get_DIFF_COEF_DIVDX(intface_type, HDC,  W_i, W_j, Value_i, Value_j, sigma_i, sigma_j)
        implicit none
        integer, intent(in) :: intface_type
        real, intent(in) :: Value_i, Value_j, W_i, W_j, HDC
        real, optional, intent(in) :: sigma_i, sigma_j
        !Local variable
        logical :: div_by_zero

        div_by_zero =  abs(Value_i + Value_j) < 1e-15
        if (intface_type == 0 ) then!No mean
          get_DIFF_COEF_DIVDX = Value_i
          !Harmonic mean, also used for Rock saturated conductivity
        else if ((intface_type <= 20 .and. intface_type > 0) .and. .not. div_by_zero) then
          get_DIFF_COEF_DIVDX = Value_i * Value_j * (W_j + W_i)/(Value_i *W_j + Value_j*W_i )
        !   !40 is for the mean of the coupling terms
        else if (intface_type > 20 .and.  (abs(Sigma_i + Sigma_j) > 1e-15) ) then
          get_DIFF_COEF_DIVDX = (Value_i * Sigma_j * W_i + Sigma_i * Value_j *W_j) / &
          (W_j*Sigma_i + W_i*Sigma_j)
        else !Normal mean
          get_DIFF_COEF_DIVDX = (Value_i * W_i + Value_j *W_j) / (W_j + W_i)
        end if
        !Divide now by the distance between nodes so it is a diffusion coefficient
        get_DIFF_COEF_DIVDX = get_DIFF_COEF_DIVDX/HDC
      end function get_DIFF_COEF_DIVDX

    end subroutine generate_Laplacian_system
    !>     ---------------------------------------------------------------
    !>     - this subroutine computed the surface area at the Gi point (SCVDETWEI)
    !>     - this subroutine calculates the control volume (CV)
    !>     - CVNORMX, CVNORMY, CVNORMZ normals at the Gaussian
    !>     - integration points GI. NODI = the current global
    !>     - node number for the co-ordinates.
    !>     - (XC,YC,ZC) is the centre of CV NODI
    !>
    !>     ---------------------------------------------------------------
    !>    - date last modified : 25/08/2020
    !>     ---------------------------------------------------------------
    SUBROUTINE SCVDETNX( Mdims, ndgln, X_ALL, CV_funs, CV_GIdims, on_domain_boundary, between_elements, ELE, GI,SCVDETWEI, CVNORMX_ALL,XC_ALL, X_NOD, X_NODJ)
      IMPLICIT NONE
      type(multi_dimensions), intent( in ) :: Mdims
      type(multi_ndgln), intent(in) :: ndgln
      real, dimension(:,:) :: X_ALL
      type(multi_shape_funs), intent(in) :: CV_funs
      type(multi_GI_dimensions), intent(in) :: CV_GIdims
      INTEGER, intent( in ) :: ELE, GI, X_NOD, X_NODJ
      REAL, DIMENSION( Mdims%ndim ), intent( in ) ::   XC_ALL
      REAL, DIMENSION( Mdims%ndim, CV_GIdims%scvngi ), intent( inout ) :: CVNORMX_ALL
      REAL, DIMENSION( : ), intent( inout ) :: SCVDETWEI
      logical, intent(in) :: on_domain_boundary, between_elements
      !     - Local variables
      INTEGER :: NODJ,  JLOC
      REAL :: A, DETJ, DXDLX, DXDLY, DYDLX, DYDLY, DZDLX, DZDLY, TWOPI, RGI, RDUM
      real, dimension(3) :: POSVGI, DLX,DLY
      !ewrite(3,*)' In SCVDETNX'
      POSVGI = 0.0
      Conditional_Dimension: IF( Mdims%ndim == 3 ) THEN

        !ewrite(3,*)' In SCVDETNX'

        POSVGI = 0.0
        DLX = 0.; DLY=0.
        do JLOC = 1, Mdims%x_nloc
          NODJ = ndgln%x((ELE-1)*Mdims%x_nloc+JLOC)
          DLX = DLX + CV_funs%scvfenslx(JLOC,GI)*X_ALL(:,NODJ)
          DLY = DLY + CV_funs%scvfensly(JLOC,GI)*X_ALL(:,NODJ)
          POSVGI = POSVGI + CV_funs%scvfen(JLOC,GI)*X_ALL(:,NODJ)
        end do

        !To calculate the sign of the normal an average between the center of the continuous CV and the center of mass is used
        !this is required as the center of mass has shown not to be reliable and the center of the continuous CV is a particular point that can lead
        !to failures to obtain the sign (perpendicular vectors in a flat boundary); For discontinuous and boundaries we use the old method
        IF ( on_domain_boundary .or. between_elements) then!sprint_to_do between elements use both barycentres?
          POSVGI = POSVGI - (0.8*X_ALL(1:Mdims%ndim, X_NOD) + 0.2*XC_ALL(1:Mdims%ndim))
        else !Use centres of the continuous control volumes, i.e. corners of the elements
          POSVGI = X_ALL(1:Mdims%ndim, X_NODJ) - X_ALL(1:Mdims%ndim, X_NOD)
        end if
        !Obtain normal using the rotational of the two vectors
        CVNORMX_ALL(:,GI) = cross_product(DLX,DLY)
        !     - Calculate the determinant of the Jacobian at Gauss pnt GI.
        DETJ = sum(DLX**2.)
        !Sign and normalisation value
        A = SIGN( 1.0 / DETJ, sum(CVNORMX_ALL(:,GI) * POSVGI) )
        !Normalise
        CVNORMX_ALL(:,GI) = CVNORMX_ALL(:,GI) * A
        !Calculate the determinant times the surface weight at Gauss pnt GI.
        SCVDETWEI(GI) = DETJ*CV_funs%scvfeweigh(GI)

      ELSE IF(Mdims%ndim == 2) THEN

        TWOPI = 1.0

        RGI   = 0.0
        DXDLX = 0.0;DXDLY = 0.0
        DYDLX = 0.0;DYDLY = 0.0
        DZDLX = 0.0
        !
        !     - Note that we set the derivative wrt to y of coordinate z to 1.0
        !
        DZDLY = 1.0

        do  JLOC = 1, Mdims%x_nloc! Was loop 300

          NODJ = ndgln%x((ELE-1)*Mdims%x_nloc+JLOC)

          DXDLX = DXDLX + CV_funs%scvfenslx(JLOC,GI)*X_ALL(1,NODJ)
          DYDLX = DYDLX + CV_funs%scvfenslx(JLOC,GI)*X_ALL(2,NODJ)

          POSVGI(1:Mdims%ndim) = POSVGI(1:Mdims%ndim) + CV_funs%scvfen(JLOC,GI)*X_ALL(1:Mdims%ndim,NODJ)

          RGI = RGI + CV_funs%scvfen(JLOC,GI)*X_ALL(2,NODJ)

        end do ! Was loop 300
        !To calculate the sign of the normal an average between the center of the COntinuous CV and the center of mass is used
        POSVGI(1:Mdims%ndim) = POSVGI(1:Mdims%ndim) - (0.8*X_ALL(1:Mdims%ndim, X_NOD) + 0.2*XC_ALL(1:Mdims%ndim))

        RGI = 1.0

        DETJ = SQRT( DXDLX**2 + DYDLX**2 )
        SCVDETWEI(GI)  = TWOPI*RGI*DETJ*CV_funs%scvfeweigh(GI)
        !
        !     - Calculate the normal at the Gauss pts
        !     - TANX1 = DXDLX, TANY1 = DYDLX, TANZ1 = DZDLX,
        !     - TANX2 = DXDLY, TANY2 = DYDLY, TANZ2 = DZDLY
        !     - Perform cross-product. N = T1 x T2
        !
        CALL NORMGI( CVNORMX_ALL(1,GI), CVNORMX_ALL(2,GI), RDUM,&
        DXDLX,       DYDLX,       DZDLX, &
        DXDLY,       DYDLY,       DZDLY,&
        POSVGI(1),     POSVGI(2),     POSVGI(3) )

      ! ELSE
        ! ! For 1D...
        ! do  JLOC = 1, Mdims%x_nloc! Was loop 300

        !   NODJ = ndgln%x((ELE-1)*Mdims%x_nloc+JLOC)

        !   POSVGI(1) = POSVGI(1) + CV_funs%scvfen(JLOC,GI)*X_ALL(1,NODJ)

        ! end do ! Was loop 300
        ! !
        ! !     - Note that POSVGIX and POSVGIY can be considered as the components
        ! !     - of the Gauss pnt GI with the co-ordinate origin positioned at the
        ! !     - current control volume NODI.
        ! !
        ! POSVGI(1) = POSVGI(1) - XC_ALL(1)
        ! ! SIGN(A,B) sign of B times A.
        ! CVNORMX_ALL(1,GI) = SIGN( 1.0, POSVGI(1) )

        ! DETJ = 1.0
        ! SCVDETWEI(GI)  = DETJ*CV_funs%scvfeweigh(GI)


      ENDIF Conditional_Dimension

      END SUBROUTINE SCVDETNX

!SPRINT_TO_DO REMOVEME
    ! subroutine sum_saturation_to_unity(nphase, Imble_frac, saturation)
    !
    !     integer :: nphase
    !     real, dimension(:), intent ( inout ) :: saturation
    !     real, dimension(:,:), intent ( in ) :: Imble_frac
    !     ! local
    !     real, dimension(nphase) :: Normalized_sat
    !     real :: maxsat, minsat, correction, sum_of_phases, moveable_sat
    !     integer :: iphase
    !
    !     ! assume immobile fraction in the model is the same, use ele = 1
    !     moveable_sat = 1.0 - sum(Imble_frac(:,1))
    !
    !     !Work in normalized saturation here
    !     Normalized_sat = (saturation - Imble_frac(:, 1))/moveable_sat
    !     sum_of_phases = sum(Normalized_sat)
    !     correction = (1.0 - sum_of_phases)
    !
    !     !Spread the error to all the phases weighted by their moveable presence in that CV
    !     !Increase the range to look for solutions by allowing oscillations below 0.01 percent
    !     if (abs(correction) > 1d-8) saturation = (Normalized_sat * &
    !         (1.0 + correction/sum_of_phases))* moveable_sat + Imble_frac(:, 1)
    !
    !     !Make sure saturation is between bounds after the modification
    !     do iphase = 1, nphase
    !         minsat = Imble_frac(iphase, 1)
    !         maxsat = moveable_sat + minsat
    !         saturation(iphase) =  min(max(minsat, saturation(iphase)),maxsat)
    !     end do
    !
    !     return
    ! end subroutine sum_saturation_to_unity


      SUBROUTINE SATURATION_ASSEMB( petsc_ACV, packed_state, &
        final_phase, Mdims, CV_GIdims, CV_funs, Mspars, ndgln, Mmat, upwnd, &
        saturation, velocity, density, DEN_ALL, DENOLD_ALL, DT, SUF_SIG_DIAGTEN_BC, &
        SOURCT_ALL, Phase_with_Pc, &
        assemble_collapsed_to_one_phase, getResidual)
        ! Inputs/Outputs
        IMPLICIT NONE
        type(petsc_csr_matrix), intent( inout ) :: petsc_ACV
        type( state_type ), intent( inout ) :: packed_state
        integer, intent(in) ::  final_phase
        type(multi_dimensions), intent(in) :: Mdims
        type(multi_GI_dimensions), intent(in) :: CV_GIdims
        type(multi_shape_funs), intent(inout) :: CV_funs
        type(multi_sparsities), intent(in) :: Mspars
        type(multi_ndgln), intent(in) :: ndgln
        type (multi_matrices), intent(inout) :: Mmat
        type (porous_adv_coefs), intent(inout) :: upwnd
        type(tensor_field), intent(inout), target :: saturation
        type(tensor_field), intent(in), target :: density
        type(tensor_field), intent(in) :: velocity

        REAL, DIMENSION( :, : ), target, intent( inout ) :: DEN_ALL
        REAL, DIMENSION( :, : ), intent( inout ) :: DENOLD_ALL
        REAL, intent( in ) :: DT
        REAL, DIMENSION( :, : ), intent( in ) :: SUF_SIG_DIAGTEN_BC
        REAL, DIMENSION( :, : ), intent( in) :: SOURCT_ALL
        !Variables for Vanishing artificial diffusion
        integer, optional, intent(in) :: Phase_with_Pc
        logical, optional, intent(in) ::  assemble_collapsed_to_one_phase
        logical, optional, intent(in) ::  getResidual
        ! ###################Local variables############################
        REAL, DIMENSION( :, : ), pointer :: MEAN_PORE_CV

        !        ===>  LOGICALS  <===
        ! if integrate_other_side then just integrate over a face when cv_nodj>cv_nodi
        logical, PARAMETER :: integrate_other_side= .true.
        LOGICAL :: GETMAT, D1, D3, INTEGRAT_AT_GI, QUAD_OVER_WHOLE_ELE
        logical :: skip, zero_vel_BC
        ! GRAVTY is used in the free surface method only...
        !        ===> GENERIC INTEGERS <===
        INTEGER :: ELE, ELE2, GI, GCOUNT, SELE, U_KLOC, CV_ILOC, CV_JLOC, IPHASE, &
            CV_NODJ, CV_NODI, U_NODK, X_NODI,  X_NODJ, MAT_NODI,  MAT_NODJ, CV_SILOC
        INTEGER :: IDIM, ELE3, U_SKLOC, global_face, nb
        integer, dimension(:), pointer :: neighbours
        !        ===>  GENERIC REALS  <===
        REAL :: HDC, RSUM, auxR
        REAL, dimension(final_phase) :: BCZERO
        !Local copy of saturations and densities
        real, dimension(final_phase) :: LOC_T_J, LOC_T_I
        LOGICAL, DIMENSION( Mdims%x_nonods ) :: X_SHARE
        integer, dimension (Mdims%cv_nloc) ::CV_OTHER_LOC
        integer, dimension (Mdims%cv_snloc) :: CV_SLOC2LOC
        integer, dimension (Mdims%u_snloc) :: U_SLOC2LOC

        real, dimension (:), pointer :: MASS_ELE
        type(vector_field), pointer :: vfield
        REAL, DIMENSION( Mdims%ndim, CV_GIdims%scvngi ) :: CVNORMX_ALL
        REAL, DIMENSION( :,: ), pointer :: XC_CV_ALL
        REAL, DIMENSION( Mdims%ndim,final_phase,Mdims%u_nloc ) :: UGI_COEF_ELE_ALL
        REAL, DIMENSION( :, : ), allocatable :: CAP_DIFFUSION
        !###Variables for shape function calculation###
        type (multi_dev_shape_funs) :: SdevFuns
        ! Variables used in GET_INT_VEL_NEW:
        REAL, DIMENSION ( Mdims%ndim, final_phase, Mdims%u_nloc ) :: LOC_U, LOC_NU
        REAL, DIMENSION ( Mdims%ndim, final_phase, Mdims%u_snloc ) :: SLOC_NU
        INTEGER :: U_SNODK
        ! nphase Variables:
        real, dimension(final_phase)::NDOTQ, INCOME, CAP_DIFF_COEF_DIVDX, NDOTQNEW, LIMT, LIMD, LIMDT
        REAL , DIMENSION( Mdims%ndim, final_phase ) :: NUGI_ALL
        LOGICAL :: integrate_other_side_and_not_boundary
        !Working variables
        real, dimension(:,:), pointer :: T_ALL, TOLD_ALL, X_ALL
        real, dimension(:, :, :), pointer :: U_ALL, NU_ALL, NUOLD_ALL
        real, dimension( final_phase ) :: R_PHASE

        !! boundary_condition fields
        type(tensor_field) :: velocity_BCs,saturation_BCs, density_BCs
        type(tensor_field) :: pressure_BCs
        INTEGER, DIMENSION( 1 , Mdims%nphase , surface_element_count(saturation) ) :: WIC_T_BC_ALL, WIC_D_BC_ALL
        INTEGER, DIMENSION( Mdims%ndim , Mdims%nphase , surface_element_count(saturation) ) :: WIC_U_BC_ALL
        type( tensor_field ), pointer ::  pressure
        INTEGER, DIMENSION ( 1,Mdims%npres,surface_element_count(saturation) ) :: WIC_P_BC_ALL
        REAL, DIMENSION( :,:,: ), pointer :: SUF_T_BC_ALL
        REAL, DIMENSION(:,:,: ), pointer :: SUF_D_BC_ALL
        REAL, DIMENSION(:,:,: ), pointer :: SUF_U_BC_ALL
        REAL, DIMENSION( :,:,: ), allocatable, target :: SUF_T_BC
        real, dimension( final_phase) :: LOC_RES_I, LOC_RES_J, LOC_MAT_II, LOC_MAT_JJ, LOC_MAT_IJ, LOC_MAT_JI
        REAL, DIMENSION ( Mdims%ndim,final_phase ) :: UDGI2_ALL, ROW_SUM_INV_VI, ROW_SUM_INV_VJ, UDGI_ALL_FOR_INV
        type( vector_field ), pointer :: MeanPoreCV
        type( vector_field_pointer ), dimension(1) :: PSI_AVE,PSI_INT
        type( tensor_field ), pointer :: old_saturation

        ! variables for pipes (that are needed in cv_assemb as well), allocatable because they are big and barely used
        Real, dimension(:), pointer :: MASS_CV
        !Permeability and immobile fractions
        type( tensor_field ), pointer :: perm
        real, dimension( : , : ), pointer ::Imble_frac
        !Variables for Vanishing artificial diffusion (VAD)
        logical :: VAD_activated, on_domain_boundary
        !Variable to decide if we are introducing the sum of phases = 1 in Ct or elsewhere
        logical :: Solve_all_phases
        !Variables for assemble_collapsed_to_one_phase; Note that diffusion parameters etc need
        logical :: loc_assemble_collapsed_to_one_phase !to be then scaled before getting into this subroutine
        integer :: assembly_phase

        !Variables for get int_vel_porous_vel
        logical :: iv_Incomming_flow
        REAL, DIMENSION(Mdims%ndim) :: iv_SUF_SIG_DIAGTEN_BC_GI
        INTEGER :: iv_u_kloc, iv_u_skloc, iv_cv_kloc, iv_idim, iv_CV_SKLOC, iv_CV_SNODK, iv_CV_SNODK_IPHA, iv_IPHASE


        !Decide if we are solving for nphases-1
        Solve_all_phases = .not. have_option("/numerical_methods/solve_nphases_minus_one")
        !Check vanishing artificial diffusion options
        VAD_activated = .false.  ! pscpsc when the rest works. activate this again

        loc_assemble_collapsed_to_one_phase = .false.
        if (present_and_true(assemble_collapsed_to_one_phase)) then
          loc_assemble_collapsed_to_one_phase = .true.
        end if

        !#################SET WORKING VARIABLES#################
        call get_var_from_packed_state(packed_state,PressureCoordinate = X_ALL,&
           OldNonlinearVelocity = NUOLD_ALL, NonlinearVelocity = NU_ALL)
        call get_var_from_packed_state(packed_state, CV_Immobile_Fraction = Imble_frac)
        !For every Field_selector value but 3 (saturation) we need U_ALL to be NU_ALL
        U_ALL => NU_ALL

        old_saturation=>extract_tensor_field(packed_state,GetOldName(saturation))
        T_ALL =>saturation%val(1,:,:)
        TOLD_ALL =>old_saturation%val(1,:,:)
        if (saturation%name == "PackedPhaseVolumeFraction") call get_var_from_packed_state(packed_state,Velocity = U_ALL)  ! pscpsc why do we do this? we bring in velocity
       !################## END OF SET VARIABLES ##################

        !! Get boundary conditions from field
        call get_entire_boundary_condition(saturation,['weakdirichlet'],saturation_BCs,WIC_T_BC_ALL)
        call get_entire_boundary_condition(density,['weakdirichlet'],density_BCs,WIC_D_BC_ALL)
        call get_entire_boundary_condition(velocity,['weakdirichlet'],velocity_BCs,WIC_U_BC_ALL)
        pressure => EXTRACT_TENSOR_FIELD( PACKED_STATE, "PackedFEPressure" )
        call get_entire_boundary_condition(pressure,['weakdirichlet','freesurface  '],pressure_BCs,WIC_P_BC_ALL)

        !! reassignments to old arrays, to be discussed
        SUF_T_BC_ALL=>saturation_BCs%val
        SUF_D_BC_ALL=>density_BCs%val
        SUF_U_BC_ALL=>velocity_BCs%val

        ewrite(3,*) 'In SATURATION_ASSEMB'

        QUAD_OVER_WHOLE_ELE=.FALSE.
        !Pointer to permeability
        perm=>extract_tensor_field(packed_state,"Permeability")
        CVNORMX_ALL=0.0

        ! The procity mapped to the CV nodes
        D1 = ( Mdims%ndim == 1 )
        D3 = ( Mdims%ndim == 3 )
        GETMAT = .TRUE.

        X_SHARE = .FALSE.

        !###############Conditional allocations######################
        ! IF ( VAD_activated) THEN

        !     ALLOCATE( CAP_DIFFUSION( final_phase, Mdims%mat_nonods ) )
        !     !Introduce the information in CAP_DIFFUSION
        !     CAP_DIFFUSION = 0.!Initialize to zero just in case
        !     do ele = 1, Mdims%totele
        !         do CV_ILOC = 1, Mdims%cv_nloc
        !             CV_NODI = ndgln%cv(CV_ILOC + (ele-1) * Mdims%cv_nloc)
        !             MAT_NODI = ndgln%mat(CV_ILOC + (ele-1) * Mdims%cv_nloc)
        !             CAP_DIFFUSION(Phase_with_Pc, MAT_NODI) = &
        !                 - T_ALL(Phase_with_Pc, CV_NODI) * VAD_parameter(CV_NODI)
        !         end do
        !     end do
        ! ENDIF

        ndotq = 0.

      ! Retrieve from packed_state he mass of the CVs and their barycentres
      psi_int(1)%ptr=>extract_vector_field(packed_state,"CVIntegral")
      psi_ave(1)%ptr=>extract_vector_field(packed_state,"CVBarycentre")
      vfield => extract_vector_field(packed_state,"MASS_ELE")
      MeanPoreCV=>extract_vector_field(packed_state,"MeanPoreCV")
      MASS_ELE => vfield%val(1,:)
      XC_CV_ALL => psi_ave(1)%ptr%val
      MASS_CV   => psi_int(1)%ptr%val(1,:)
      MEAN_PORE_CV=>MeanPoreCV%val  !pscpsc this should do as meanporecv has been calculated for sure before calling this

      !Obtain elements surrounding an element (FACE_ELE) only if it is not stored yet
      if (.not. associated(Mmat%FACE_ELE)) then
        allocate(Mmat%FACE_ELE(CV_GIdims%nface, Mdims%totele))
        Mmat%FACE_ELE = 0.
        CALL CALC_FACE_ELE( Mmat%FACE_ELE, Mdims%totele, Mdims%stotel, CV_GIdims%nface, &
        Mspars%ELE%fin, Mspars%ELE%col, Mdims%cv_nloc, Mdims%cv_snloc, Mdims%cv_nonods, ndgln%cv, ndgln%suf_cv, &
        CV_funs%cv_sloclist, Mdims%x_nloc, ndgln%x )
      end if
      if (getResidual) call zero(Mmat%CV_RHS)
      IF ( GETMAT ) THEN
          call zero(petsc_ACV)
      END IF
      GLOBAL_FACE = 0

      !Allocate derivatives of the shape functions
      call allocate_multi_dev_shape_funs(CV_funs%scvfenlx_all, CV_funs%sufenlx_all, SdevFuns)

      !###########################################
      Loop_Elements: DO ELE = 1, Mdims%totele
          if (IsParallel()) then
              if (.not. assemble_ele(saturation,ele)) then
                  skip=.true.
                  neighbours=>ele_neigh(saturation,ele)
                  do nb=1,size(neighbours)
                      if (neighbours(nb)<=0) cycle
                      if (assemble_ele(saturation,neighbours(nb))) then
                          skip=.false.
                          exit
                      end if
                  end do
                  if (skip) cycle
              end if
          end if

          !Local copies of U IS THIS NEEDED?????
          DO U_KLOC = 1, Mdims%u_nloc
            U_NODK = ndgln%u( ( ELE - 1 ) * Mdims%u_nloc + U_KLOC )
            LOC_U( :, :, U_KLOC)=U_ALL( :, 1:final_phase, U_NODK)  !pscpsc I think for porous media they are both the same
            LOC_NU( :, :, U_KLOC)=NU_ALL( :, 1:final_phase, U_NODK)!pscpsc I think for porous media they are both the same
          END DO
          Loop_CV_ILOC: DO CV_ILOC = 1, Mdims%cv_nloc ! Loop over the nodes of the element

              ! Global node number of the local node
              CV_NODI = ndgln%cv( ( ELE - 1 ) * Mdims%cv_nloc + CV_ILOC )
              X_NODI = ndgln%x( ( ELE - 1 ) * Mdims%x_nloc  + CV_ILOC )
              MAT_NODI = ndgln%mat( ( ELE - 1 ) * Mdims%cv_nloc + CV_ILOC )

              ! Generate some local variables to reduce slicing (sprint_to_do this is a waste...)
              LOC_T_I = T_ALL(1:final_phase, cv_nodi)
              ! Loop over quadrature (gauss) points in ELE neighbouring ILOC
              Loop_GCOUNT: DO GCOUNT = CV_funs%findgpts( CV_ILOC ), CV_funs%findgpts( CV_ILOC + 1 ) - 1
                  ! CV_funs%colgpts stores the local Gauss-point number in the ELE
                  GI = CV_funs%colgpts( GCOUNT )
                  ! Get the neighbouring node for node ILOC and Gauss point GI
                  CV_JLOC = CV_funs%cv_neiloc( CV_ILOC, GI )
                  ELE2 = 0
                  SELE = 0
                  CV_SILOC=0
                  INTEGRAT_AT_GI = .TRUE.
                  ! CV_OTHER_LOC=0
                  Conditional_CheckingNeighbourhood: IF ( CV_JLOC == -1 ) THEN
                      ! We are on the boundary or next to another element.  Determine CV_OTHER_LOC
                      ! CV_funs%cvfem_on_face(CV_KLOC,GI)=.TRUE. if CV_KLOC is on the face that GI is centred on.
                      ! Look for these nodes on the other elements.
                      CALL FIND_OTHER_SIDE_FAST( CV_OTHER_LOC, Mdims%cv_nloc, INTEGRAT_AT_GI, &
                          Mdims%x_nloc, ndgln%x,  &
                          Mdims%cv_snloc, CV_funs%cvfem_on_face( :, GI ), X_SHARE, ELE, ELE2,  &
                          Mspars%ELE%fin, Mspars%ELE%col, .false. )

                      IF ( INTEGRAT_AT_GI ) THEN
                          CV_JLOC = CV_OTHER_LOC( CV_ILOC )
                          SELE = 0
                          ELE3=0
                          IF ( CV_JLOC == 0 ) THEN ! We are on the boundary of the domain or subdomain
                              CV_JLOC = CV_ILOC
                              ! Calculate SELE, CV_SILOC, U_SLOC2LOC, CV_SLOC2LOC
                              CALL CALC_SELE( ELE, ELE3, SELE, CV_SILOC, CV_ILOC, U_SLOC2LOC, CV_SLOC2LOC, &
                                  Mmat%FACE_ELE, GI, CV_funs, Mdims, CV_GIdims,&
                                  ndgln%cv, ndgln%u, ndgln%suf_cv, ndgln%suf_u )
                          END IF
                          INTEGRAT_AT_GI = .NOT.( (ELE==ELE2) .AND. (SELE==0) )
                      END IF
                  END IF Conditional_CheckingNeighbourhood
                  !Avoid integrating across the middle of a CV on the boundaries of elements
                  !For disconditnuous pressure this is always true
                  Conditional_integration: IF ( INTEGRAT_AT_GI ) THEN
                      on_domain_boundary = ( SELE /= 0 )
                      CV_NODJ = ndgln%cv( ( ELE - 1 )  * Mdims%cv_nloc + CV_JLOC )
                      X_NODJ = ndgln%x( ( ELE - 1 )  * Mdims%cv_nloc + CV_JLOC )
                      MAT_NODJ = ndgln%mat( ( ELE - 1 )  * Mdims%cv_nloc + CV_JLOC )
                      !Create local variables to reduce slicing
                      LOC_T_J = T_ALL(1:final_phase, cv_nodj)

                      if((.not.integrate_other_side).or.(CV_NODJ >= CV_NODI)) then
                          integrate_other_side_and_not_boundary = integrate_other_side.and.(SELE.LE.0)
                          GLOBAL_FACE = GLOBAL_FACE + 1
                          ! Calculate the control volume normals at the Gauss pts. Internal subroutine for speed
                          CALL SCVDETNX( Mdims, ndgln, X_ALL, CV_funs, CV_GIdims, on_domain_boundary, .false.,&
                                ELE, GI, SdevFuns%DETWEI, CVNORMX_ALL,XC_CV_ALL( :, CV_NODI ), X_NODI, X_NODJ)

                          ! Compute the distance HDC between the nodes either side of the CV face
                          ! (this is needed to compute the local courant number and the non-linear theta)
                          IF ( on_domain_boundary) THEN
                              HDC = SQRT( SUM( (XC_CV_ALL(1:Mdims%ndim,CV_NODI)-X_ALL(1:Mdims%ndim,X_NODI))**2) )
                          ELSE
                              HDC = SQRT( SUM( (XC_CV_ALL(1:Mdims%ndim,CV_NODI)-XC_CV_ALL(1:Mdims%ndim,CV_NODJ))**2) )
                          END IF
                          IF ( on_domain_boundary ) THEN
                              DO U_SKLOC = 1, Mdims%u_snloc
                                  U_KLOC = U_SLOC2LOC( U_SKLOC )
                                  U_NODK = ndgln%u(( ELE - 1 ) * Mdims%u_nloc + U_KLOC )
                                  U_SNODK = ( SELE - 1 ) * Mdims%u_snloc + U_SKLOC
                                  SLOC_NU(:, :, U_SKLOC) = NU_ALL(:, 1:final_phase, U_NODK)
                              END DO
                          END IF
                          !------------------
                          ! Calculate NDOTQ and INCOME on the CV boundary at quadrature pt GI.
                          !Calling the functions directly instead inside a wrapper saves a around a 5%
                          CALL GET_INT_VEL_POROUS_VEL( NDOTQNEW, NDOTQ, INCOME, &
                              LOC_NU, SLOC_NU, UGI_COEF_ELE_ALL, &
                              upwnd%inv_adv_coef(1,1,1:final_phase,MAT_NODI), upwnd%inv_adv_coef(1,1,1:final_phase,MAT_NODJ), &
                              NUGI_ALL)
                          If_GOT_CAPDIFFUS: IF ( VAD_activated ) THEN
                              IF(SELE == 0) THEN
                                CAP_DIFF_COEF_DIVDX = 0.0
                                !Project permeability at the GI point
                                auxR = 0.
                                do idim = 1, Mdims%ndim
                                    do iv_idim = 1, Mdims%ndim
                                        auxR = auxR + CVNORMX_ALL(idim, GI) * perm%val(idim,iv_idim,ele) * CVNORMX_ALL(iv_idim, GI)
                                    end do
                                end do
                                do iphase =1, final_phase
                                    CAP_DIFF_COEF_DIVDX(iphase) = auxR/HDC* (CAP_DIFFUSION( iphase, MAT_NODI )&
                                        * upwnd%inv_adv_coef(1,1,iphase,MAT_NODI)*(1.-INCOME(iphase)) +&
                                        CAP_DIFFUSION( iphase, MAT_NODJ ) * upwnd%inv_adv_coef(1,1,iphase,MAT_NODJ) * INCOME(iphase))
                                end do
                              ELSE
                                  CAP_DIFF_COEF_DIVDX = 0.0
                              ENDIF
                              !Distribute the capillary coefficient over the phases to ensure mass conservation
                              !This is very important as it allows to use the over-relaxation parameter safely
                              !and reduce the cost of using capillary pressure in several orders of magnitude
                              do iphase =1, final_phase
                                if (iphase == phase_with_pc) then
                                    CAP_DIFF_COEF_DIVDX(1:final_phase) =  CAP_DIFF_COEF_DIVDX(phase_with_pc)/Mdims%n_in_pres
                                else!VAD is actually divided by wetting density so we need to adjust that when doing the other phases
                                    CAP_DIFF_COEF_DIVDX(1:final_phase) =  CAP_DIFF_COEF_DIVDX(phase_with_pc)/Mdims%n_in_pres&
                                        * Density%val(1,iphase,CV_NODI)/Density%val(1,phase_with_pc,CV_NODI)
                                end if
                              end do
                          ELSE
                              CAP_DIFF_COEF_DIVDX = 0.0
                          END IF If_GOT_CAPDIFFUS

                          !Use upwinding to obtaing the values
                        IF ( on_domain_boundary ) THEN
                            !saturation
                            do iphase = 1, final_phase
                                if ( WIC_T_BC_ALL( 1,iphase, SELE ) /= WIC_T_BC_DIRICHLET )then
                                    LIMT(iphase) = LOC_T_I(iphase)
                                ELSE
                                    LIMT(iphase) = LOC_T_I(iphase) * (1.0-INCOME(iphase)) + INCOME(iphase)* SUF_T_BC_ALL( 1, iphase, CV_SILOC + Mdims%cv_snloc*( SELE- 1) )
                                END if
                                    !Density
                                if ( WIC_D_BC_ALL( 1, iphase, SELE ) /= WIC_D_BC_DIRICHLET ) then
                                    LIMD(iphase) = DEN_ALL(iphase, cv_nodi)
                                ELSE
                                    LIMD(iphase) = DEN_ALL(iphase, cv_nodi) * (1.0-INCOME(iphase)) + INCOME(iphase)* SUF_D_BC_ALL( 1, iphase, CV_SILOC + Mdims%cv_snloc*( SELE- 1) )
                                END if
                                !Saturation
                            end do
                        else
                            do iphase = 1, final_phase
                                LIMT(iphase)=LOC_T_I(iphase)*(1.0-INCOME(iphase)) + LOC_T_J(iphase)*INCOME(iphase)
                                LIMD(iphase)=DEN_ALL(iphase, cv_nodi)*(1.0-INCOME(iphase)) + DEN_ALL(iphase, cv_nodj)*INCOME(iphase)
                            end do
                        end if

                          LIMDT=LIMD*LIMT
                          ! Make allowances for no matrix stencil operating from outside the boundary.
                          BCZERO=1.0
                          IF( on_domain_boundary ) BCZERO=1.0-INCOME
                          !====================== ACV AND RHS ASSEMBLY ===================
                          ! Obtain the CV discretised advection/diffusion equations
                          LOC_RES_I=0.0; LOC_MAT_II =0.
                          LOC_RES_J=0.0; LOC_MAT_JJ =0.
                          LOC_MAT_IJ = 0.0; LOC_MAT_JI =0.
                          IF ( GETMAT ) THEN
                              ! Conservative discretisation. The matrix (PIVOT ON LOW ORDER SOLN)
                              IF ( .not.on_domain_boundary) THEN
                                !Assemble off-diagonal cv_nodi-cv_nodj
                                LOC_MAT_IJ = LOC_MAT_IJ + SdevFuns%DETWEI( GI ) * NDOTQNEW * INCOME * LIMDT! Advection
                                ! if (VAD_activated) LOC_MAT_IJ = LOC_MAT_IJ - SdevFuns%DETWEI( GI ) * CAP_DIFF_COEF_DIVDX*LIMT*LOC_T_J
                                !Assemble off-diagonal cv_nodj-cv_nodi, integrate the other CV side contribution (the sign is changed)...
                                if(integrate_other_side_and_not_boundary) then
                                  LOC_MAT_JI = LOC_MAT_JI - SdevFuns%DETWEI( GI ) * NDOTQNEW * (1. - INCOME) * LIMDT! Advection
                                  ! if (VAD_activated) LOC_MAT_JI = LOC_MAT_JI - SdevFuns%DETWEI( GI ) * CAP_DIFF_COEF_DIVDX*LIMT*LOC_T_I
                                end if
                              END IF ! endif of IF ( on_domain_boundary ) THEN ELSE

                              !Assemble diagonal of the matrix of node cv_nodi
                              LOC_MAT_II = LOC_MAT_II +  SdevFuns%DETWEI( GI ) * NDOTQNEW * ( 1. - INCOME ) * LIMDT! Advection
                              ! if (VAD_activated) LOC_MAT_II = LOC_MAT_II + SdevFuns%DETWEI( GI ) * CAP_DIFF_COEF_DIVDX*LIMT*LOC_T_I

                              !Assemble diagonal of the matrix of node cv_nodj
                              if(integrate_other_side_and_not_boundary) then
                                LOC_MAT_JJ = LOC_MAT_JJ -  SdevFuns%DETWEI( GI ) * NDOTQNEW * INCOME * LIMDT! Advection
                                ! if (VAD_activated) LOC_MAT_JJ = LOC_MAT_JJ +  SdevFuns%DETWEI( GI ) * CAP_DIFF_COEF_DIVDX*LIMT*LOC_T_J
                              endif

                          END IF  ! ENDOF IF ( GETMAT ) THEN

                          ! Put results into the RHS vector
                          if (getResidual)  then
                            LOC_RES_I =  LOC_RES_I + SdevFuns%DETWEI( GI ) * ( NDOTQNEW * LIMDT)
                            ! Subtract out 1st order term non-conservative adv.
                                ! if (VAD_activated) LOC_RES_I =  LOC_RES_I &
                                !     - SdevFuns%DETWEI(GI) * CAP_DIFF_COEF_DIVDX &  ! capillary pressure stabilization term..
                                !     *LIMT*((TOLD_ALL(1:final_phase, cv_nodj)-TOLD_ALL(1:final_phase,cv_nodi))-( LOC_T_J - LOC_T_I ))
                            if(integrate_other_side_and_not_boundary) then
                              LOC_RES_J =  LOC_RES_J  - SdevFuns%DETWEI( GI ) * (  NDOTQNEW * LIMDT)
                                ! if (VAD_activated) LOC_RES_J =  LOC_RES_J  &
                                !     -  SdevFuns%DETWEI(GI) * CAP_DIFF_COEF_DIVDX & ! capillary pressure stabilization term..
                                !     *LIMT*((TOLD_ALL(1:final_phase, cv_nodi)-TOLD_ALL(1:final_phase,cv_nodj))-( LOC_T_I - LOC_T_J ))
                            endif
                          endif
                          ! this is for the internal energy equation source term..
                          ! This is to introduce the compressibility term due to expansion and therefore the divergence of the velocity is non-zero
                          !for wells this is not straightforward <= need to CHANGE THIS FOR COMPRESSIBILITY

                          do iphase = 1, final_phase
                              assembly_phase = iphase
                              !For the RHS collapsing to assemble into phase 1 can be done just here
                              if (loc_assemble_collapsed_to_one_phase) assembly_phase = 1
                              if (getResidual) then
                                call addto(Mmat%CV_RHS,assembly_phase, CV_NODI,LOC_RES_I(iphase))
                                call addto(Mmat%CV_RHS,assembly_phase, CV_NODJ,LOC_RES_J(iphase))
                              endif
                              !Introduce the information into the petsc_ACV matrix
                              call addto(petsc_ACV,assembly_phase,assembly_phase,cv_nodi,cv_nodi, LOC_MAT_II(iphase) )
                              call addto(petsc_ACV,assembly_phase,assembly_phase,cv_nodj,cv_nodj, LOC_MAT_JJ(iphase) )
                              call addto(petsc_ACV,assembly_phase,assembly_phase,cv_nodi,cv_nodj, LOC_MAT_IJ(iphase) )
                              call addto(petsc_ACV,assembly_phase,assembly_phase,cv_nodj,cv_nodi, LOC_MAT_JI(iphase) )
                          end do
                        endif ! if(CV_NODJ.ge.CV_NODI) then
                  END IF Conditional_integration
              END DO Loop_GCOUNT
          END DO Loop_CV_ILOC
      END DO Loop_Elements
      !Add compressibility to the transport equation/add time derivative term
      Loop_CVNODI2: DO CV_NODI = 1, Mdims%cv_nonods ! Put onto the diagonal of the matrix
          LOC_RES_I=0.0; LOC_MAT_II =0.
          R_PHASE = MEAN_PORE_CV( 1, CV_NODI ) * Mass_CV( CV_NODI ) / DT
          !Diagonal term Vol/dt * rho and accompaniying rhs term
          do iphase = 1, final_phase
              LOC_MAT_II(iphase) = LOC_MAT_II(iphase) + DEN_ALL(iphase, cv_nodi) * R_PHASE(iphase)* T_ALL(iphase, cv_nodi)
              if (getResidual)  LOC_RES_I(IPHASE)=LOC_RES_I(IPHASE)  &
                            + DEN_ALL(iphase, cv_nodi) * R_PHASE(iphase)* T_ALL(iphase, cv_nodi) &
                            -(+ Mass_CV( CV_NODI ) * SOURCT_ALL( IPHASE, CV_NODI )&
                              + ( DENOLD_ALL(iphase, cv_nodi) ) &
                              * R_PHASE(IPHASE) * TOLD_ALL(iphase, cv_nodi))
          END DO

          do iphase = 1, final_phase
              assembly_phase = iphase
              !For the RHS collapsing to assemble into phase 1 can be done just here
              if (loc_assemble_collapsed_to_one_phase) assembly_phase = 1
              if (getResidual)  call addto(Mmat%CV_RHS,assembly_phase, CV_NODI,LOC_RES_I(IPHASE))
              !Introduce the information into the petsc_ACV matrix
              call addto(petsc_ACV,assembly_phase,assembly_phase,cv_nodi,cv_nodi, LOC_MAT_II(iphase) )
        end do
      END DO Loop_CVNODI2


          !deallocate(R_PRES,R_PHASE,MEAN_PORE_CV_PHASE)
      !Assemble the part of the wells matrix and create corresponding RHS, absoprtions, etc.
      ! if (Mdims%npres >1) call ASSEMBLE_PIPE_TRANSPORT_AND_CTY( state, packed_state, saturation, den_all, denold_all, &
      !                       final_phase, &! final_phase => reservoir domain
      !                       Mdims, ndgln, well_dummy7, CV_P, SOURCT_ALL, well_dummy8, WIC_T_BC_ALL,WIC_D_BC_ALL, WIC_U_BC_ALL, &
      !                       SUF_T_BC_ALL,SUF_D_BC_ALL,SUF_U_BC_ALL, .true., .false., .true., getResidual,Mmat, Mspars, upwnd, .false., DT, &
      !                       pipes_aux, well_dummy4, well_dummy6,mean_pore_cv, MEAN_PORE_CV, eles_with_pipe, .false.,&  ! pscpsc to be added MEN_PORE_CV_TOTAL?
      !                       1.0, MASS_CV, well_dummy4, MASS_ELE, well_dummy2, well_dummy3,&
      !                       well_dummy1, loc_assemble_collapsed_to_one_phase )

      ! Deallocating temporary working arrays
      call deallocate_multi_dev_shape_funs(SdevFuns)

      call deallocate(saturation_BCs)
      call deallocate(density_BCs)
      call deallocate(velocity_BCs)
      call deallocate(pressure_BCs)

        !These three variables are allocated simultaneously so only one need to be checked
        if (allocated(suf_t_bc)) deallocate( suf_t_bc)
        if (VAD_activated) deallocate(CAP_DIFFUSION)
        ewrite(3,*) 'Leaving CV_ASSEMB'

        RETURN
    contains

      !---------------------------------------------------------------------------
      !> @author Chris Pain, Pablo Salinas
      !> @brief Computes the flux between CVs for porous media. NDOTQNEW contains the fluxes for a given gauss integration point
      !---------------------------------------------------------------------------
      SUBROUTINE GET_INT_VEL_POROUS_VEL(NDOTQNEW, NDOTQ, INCOME, &
          LOC_NU, SLOC_NU, &
          UGI_COEF_ELE_ALL, &
          I_inv_adv_coef, J_inv_adv_coef, UDGI_ALL)
          !================= ESTIMATE THE FACE VALUE OF THE SUB-CV ===
          ! Calculate NDOTQ and INCOME on the CV boundary at quadrature pt GI.
          ! it assumes a compact_overlapping decomposition approach for velocity.
          IMPLICIT NONE
          REAL, DIMENSION( : ), intent( inout ) :: NDOTQNEW, NDOTQ, INCOME
          REAL, DIMENSION( :, :, : ), intent( in ) ::  LOC_NU, SLOC_NU
          REAL, DIMENSION( :, :, : ), intent( inout ) :: UGI_COEF_ELE_ALL!This is for the continuity equation, so we convert V into u
          REAL, DIMENSION( : ), intent( in ) :: I_inv_adv_coef, J_inv_adv_coef
          REAL, DIMENSION( :, :  ), intent( inout ) :: UDGI_ALL

          UGI_COEF_ELE_ALL=0.0
          Conditional_SELE: IF( on_domain_boundary ) THEN ! On the boundary of the domain.
              !Initialize variables
              forall (iv_iphase = 1:final_phase, iv_idim = 1:Mdims%ndim)
                  ROW_SUM_INV_VI(iv_idim,iv_iphase)=I_inv_adv_coef (iv_iphase) * SUM(perm%val(iv_idim,:,ele))
              end forall
              IF( WIC_P_BC_ALL( 1, 1, SELE) == WIC_P_BC_DIRICHLET ) THEN ! Pressure boundary condition
                DO iv_iphase = 1,final_phase
                      !(vel * shape_functions)/sigma
                      ! if (is_P0DGP1) then
                      UDGI_ALL(:, iv_iphase) = I_inv_adv_coef (iv_iphase)* matmul(perm%val(:,:,ele),&
                          LOC_NU( :, iv_iphase, 1 ) )
                      ! else
                      !     UDGI_ALL(:, iv_iphase) = I_inv_adv_coef (iv_iphase)* matmul(perm%val(:,:,ele),&
                      !         matmul(LOC_NU( :, iv_iphase, : ), CV_funs%sufen( :, GI )))
                      ! end if
                      ! Here we assume that sigma_out/sigma_in is a diagonal matrix
                      ! which effectively assumes that the anisotropy just inside the domain
                      ! is the same as just outside the domain.
                      ! Multiply by a normalized sigma tensor so that we use the
                      ! sigma from just outside the boundary:
                      DO iv_cv_skloc = 1, Mdims%cv_snloc
                          iv_cv_kloc = CV_SLOC2LOC( iv_cv_skloc )
                          IF(iv_cv_kloc==CV_ILOC) THEN
                              iv_cv_snodk = ( SELE - 1 ) * Mdims%cv_snloc + iv_cv_skloc
                              iv_cv_snodk_IPHA = iv_cv_snodk + ( iv_iphase - 1 ) * Mdims%stotel*Mdims%cv_snloc
                              iv_SUF_SIG_DIAGTEN_BC_GI( 1:Mdims%ndim ) = SUF_SIG_DIAGTEN_BC( iv_cv_snodk_IPHA, 1:Mdims%ndim )
                              exit
                          ENDIF
                      END DO
                      ! Only modify boundary velocity for incoming velocity...
                      iv_incomming_flow = DOT_PRODUCT(UDGI_ALL(:, iv_iphase), CVNORMX_ALL(:, GI)) < 0.0
                      DO iv_u_kloc = 1, Mdims%u_nloc
                          ! IF (.false.) THEN !<= this one for strong boundary conditions
                          IF (iv_incomming_flow) THEN ! Incomming...
                              UGI_COEF_ELE_ALL(:, iv_iphase, iv_u_kloc)=iv_SUF_SIG_DIAGTEN_BC_GI
                          ELSE
                              UGI_COEF_ELE_ALL(:, iv_iphase, iv_u_kloc)=1.0
                          ENDIF
                          UGI_COEF_ELE_ALL(:, iv_iphase, iv_u_kloc)= I_inv_adv_coef (iv_iphase) * matmul(perm%val(:,:,ele),UGI_COEF_ELE_ALL(:, iv_iphase, iv_u_kloc))
                      END DO
                      if(iv_incomming_flow) UDGI_ALL(:, iv_iphase) = UDGI_ALL(:, iv_iphase) * iv_SUF_SIG_DIAGTEN_BC_GI
                end do
              ELSE ! Specified vel bc.
                !Majority of the times the BCs have zero velocity, check that before doing anything to save time
                zero_vel_BC = maxval( abs(SUF_U_BC_ALL(:, :, &
                    1 + Mdims%u_snloc*(SELE-1) : Mdims%u_snloc*(SELE-1) + Mdims%u_snloc) ))<1e-30
                UDGI_ALL = 0.0; UDGI_ALL_FOR_INV = 0.0; UGI_COEF_ELE_ALL = 0.0
                DO iv_iphase = 1,final_phase
                    if (.not.zero_vel_BC) then
                      DO iv_u_skloc = 1, Mdims%u_snloc
                          iv_u_kloc = U_SLOC2LOC( iv_u_skloc )
                          IF(WIC_U_BC_ALL( 1, iv_iphase, SELE ) == 10) THEN
                              UDGI_ALL(:, iv_iphase) = UDGI_ALL(:, iv_iphase) + CV_funs%sufen( iv_u_kloc, GI ) * 0.5 * &
                                  SUF_U_BC_ALL(:, iv_iphase, Mdims%u_snloc* (SELE-1) +iv_u_skloc)
                              UDGI_ALL_FOR_INV(:, iv_iphase) = UDGI_ALL_FOR_INV(:, iv_iphase) + CV_funs%sufen( iv_u_kloc, GI ) * 0.5 * &
                                  SLOC_NU(:, iv_iphase, iv_u_skloc)
                              UGI_COEF_ELE_ALL(:, iv_iphase, iv_u_kloc)=0.5*ROW_SUM_INV_VI(:,iv_iphase)
                          ELSE
                              UDGI_ALL(:, iv_iphase) = UDGI_ALL(:, iv_iphase) + CV_funs%sufen( iv_u_kloc, GI )*SUF_U_BC_ALL(:, iv_iphase, Mdims%u_snloc* (SELE-1) +iv_u_skloc)
                          END IF

                      END DO
                      UDGI_ALL(:, iv_iphase) = UDGI_ALL(:, iv_iphase)  + I_inv_adv_coef (iv_iphase) * matmul(perm%val(:,:,ele),UDGI_ALL_FOR_INV(:, iv_iphase))
                    end if
                END DO ! PHASE LOOP
              END IF
          ELSE! IF( .not. between_elements) THEN!Only for same element/Continuous formulation !old flag: DISTCONTINUOUS_METHOD
              !vel(GI) = (vel * shape_functions)/sigma
              ! if (is_P0DGP1) then
              forall (iv_iphase = 1:final_phase, iv_idim = 1:Mdims%ndim)
                  UDGI_ALL(iv_idim, iv_iphase) = I_inv_adv_coef(iv_iphase)*LOC_NU( iv_idim, iv_iphase, 1 )
                  UDGI2_ALL(iv_idim, iv_iphase) = J_inv_adv_coef(iv_iphase)*LOC_NU( iv_idim, iv_iphase, 1 )
              end forall
              ! else
              !     do iv_iphase = 1,final_phase
              !         UDGI_ALL(:, iv_iphase) = I_inv_adv_coef(iv_iphase)*&
              !             matmul(LOC_NU( :, iv_iphase, : ), CV_funs%sufen( :, GI ))
              !         UDGI2_ALL(:, iv_iphase) = J_inv_adv_coef(iv_iphase)*&
              !             matmul(LOC_NU( :, iv_iphase, : ), CV_funs%sufen( :, GI ))
              !     end do
              ! end if
              !Get the projected velocity
              NDOTQ = 0.
              forall (iv_iphase = 1:final_phase, iv_idim = 1:Mdims%ndim)
                  NDOTQ(iv_iphase) = NDOTQ(iv_iphase) + CVNORMX_ALL(iv_idim, GI)* UDGI_ALL(iv_idim, iv_iphase)
              end forall
              ! NDOTQ  = MATMUL( CVNORMX_ALL(:, GI), UDGI_ALL )
              !Get the direction of the flow
              WHERE (NDOTQ < 0.0)
                  INCOME=1.0
              ELSE WHERE
                  INCOME=0.0
              END WHERE
              !Finally we calculate the velocity at the interface (still excluding permeability)
              DO iv_iphase = 1,final_phase
                  !Calculate contributions from each side
                  UDGI_ALL(:, iv_iphase) = UDGI_ALL(:, iv_iphase) * (1.0-INCOME(iv_iphase)) + UDGI2_ALL(:, iv_iphase) * INCOME(iv_iphase)
              END DO ! PHASE LOOP
              !Now apply the permeability to obtain finally UDGI_ALL
              if (has_anisotropic_permeability) then
                  DO iv_iphase = 1,final_phase
                      UDGI_ALL(:, iv_iphase) = matmul(UDGI_ALL(:, iv_iphase), perm%val(:,:,ele))
                  end do
              else !Avoid tensor multiplication if possible
                  forall (iv_iphase = 1:final_phase, iv_idim = 1:Mdims%ndim)
                      UDGI_ALL(iv_idim, iv_iphase) = UDGI_ALL(iv_idim, iv_iphase) * perm%val(iv_idim,iv_idim,ele)
                  end forall
              end if
              if (has_anisotropic_permeability) then
                  do iv_idim = 1, Mdims%ndim
                      auxR = SUM(perm%val(iv_idim,:,ele))
                      RSUM = auxR
                      do iv_iphase = 1, final_phase
                          ROW_SUM_INV_VI(iv_idim,iv_iphase)=I_inv_adv_coef(iv_iphase) * auxR
                          ROW_SUM_INV_VJ(iv_idim,iv_iphase)=J_inv_adv_coef(iv_iphase) * RSUM
                      end do
                  end do
              else
                  forall (iv_iphase = 1:final_phase, iv_idim = 1:Mdims%ndim)
                      ROW_SUM_INV_VI(iv_idim,iv_iphase)=I_inv_adv_coef(iv_iphase) * perm%val(iv_idim,iv_idim,ele)
                      ROW_SUM_INV_VJ(iv_idim,iv_iphase)=J_inv_adv_coef(iv_iphase) * perm%val(iv_idim,iv_idim,ele)
                  end forall
              end if
              ! if (is_P0DGP1) then
              forall (iv_iphase = 1:final_phase, iv_idim = 1:Mdims%ndim)
                  UGI_COEF_ELE_ALL(iv_idim, iv_iphase, 1)=ROW_SUM_INV_VI(iv_idim,iv_iphase)* (1.0-INCOME(iv_iphase)) &
                      + ROW_SUM_INV_VJ(iv_idim,iv_iphase)* INCOME(iv_iphase)
              end forall
                  ! else
                  !     DO iv_iphase = 1,final_phase
                  !         UGI_COEF_ELE_ALL(:, iv_iphase, :)=SPREAD(ROW_SUM_INV_VI(:,iv_iphase)* (1.0-INCOME(iv_iphase)) &
                  !             +ROW_SUM_INV_VJ(:,iv_iphase)* INCOME(iv_iphase), DIM=2, NCOPIES=Mdims%u_nloc)
                  !     END DO
                  ! end if
          ! ELSE !For discontinuous formulation (between elements but also can be used within). Does not use a TVD limiter but a weighting method
          !     !vel(GI) = (vel * shape_functions)/sigma
          !     do iv_iphase = 1,final_phase
          !         !Velocity including sigma
          !         UDGI_ALL(:, iv_iphase) = matmul(LOC_NU( :, iv_iphase, : ), CV_funs%sufen( :, GI ))
          !         !Normal flow including sigma, to know direction of flow
          !         NDOTQ(iv_iphase)  = dot_product( CVNORMX_ALL(:, GI),UDGI_ALL(:, iv_iphase))
          !         !Actual advection velocity by removing the contribution of sigma (still not normalised by permeability)
          !         UDGI_ALL(:, iv_iphase) = I_inv_adv_coef(iv_iphase) * UDGI_ALL(:, iv_iphase)
          !     end do
          !     do iv_iphase = 1,final_phase
          !         !Velocity including sigma
          !         UDGI2_ALL(:, iv_iphase) = matmul(LOC2_NU( :, iv_iphase, : ), CV_funs%sufen( :, GI ))
          !         !Normal flow including sigma, to know direction of flow
          !         NDOTQ2(iv_iphase) = dot_product( CVNORMX_ALL(:, GI),UDGI2_ALL(:, iv_iphase))
          !         !Actual advection velocity by removing the contribution of sigma (still not normalised by permeability)
          !         UDGI2_ALL(:, iv_iphase) = J_inv_adv_coef(iv_iphase)*UDGI2_ALL(:, iv_iphase)
          !     end do

          !     !Sigma averaged with the mass to be used as divisor
          !     iv_sigma_aver = 1./(I_adv_coef*MASS_CV_I+J_adv_coef*MASS_CV_J)
          !     do iv_iphase = 1,final_phase
          !       !Calculate the contribution of each side, considering sigma and the volume of the CVs
          !       if ( ( NDOTQ(iv_iphase) + NDOTQ2(iv_iphase) ) > 0.0 ) then
          !         !We redefine sigma so that it detects oscillations using first order taylor series
          !         iv_aux_tensor(iv_iphase) =  I_adv_coef(iv_iphase) + 0.5 * (LOC_T_J(iv_iphase) - LOC_T_I(iv_iphase)) * I_adv_coef_grad(iv_iphase)
          !         !We limit the value
          !         iv_aux_tensor(iv_iphase) = min(1000.*max(I_adv_coef(iv_iphase),  J_adv_coef(iv_iphase)), &
          !         max(0.001*min(I_adv_coef(iv_iphase),  J_adv_coef(iv_iphase)), iv_aux_tensor(iv_iphase) ))
          !         iv_aux_tensor(iv_iphase)= min( 1.0, I_inv_adv_coef(iv_iphase)* iv_aux_tensor(iv_iphase))
          !         !Calculate importance of each side
          !         iv_aux_tensor2(iv_iphase) = iv_aux_tensor(iv_iphase) * iv_sigma_aver(iv_iphase)* I_adv_coef(iv_iphase)*MASS_CV_I
          !         !iv_aux_tensor2 has to be calculated before since iv_aux_tensor is rewritten!
          !         iv_aux_tensor(iv_iphase) = (1.-iv_aux_tensor(iv_iphase)) + iv_aux_tensor(iv_iphase) * iv_sigma_aver(iv_iphase) * J_adv_coef(iv_iphase)*MASS_CV_J
          !       else
          !         !We redefine sigma so that it detects oscillations using first order taylor series
          !         iv_aux_tensor(iv_iphase) =  J_adv_coef(iv_iphase) + 0.5 * (LOC_T_I(iv_iphase) - LOC_T_J(iv_iphase)) * J_adv_coef_grad(iv_iphase)
          !         !We limit the value
          !         iv_aux_tensor(iv_iphase) = min(1000.*max(I_adv_coef(iv_iphase),  J_adv_coef(iv_iphase)), &
          !         max(0.001*min(I_adv_coef(iv_iphase),  J_adv_coef(iv_iphase)), iv_aux_tensor(iv_iphase) ))
          !         iv_aux_tensor(iv_iphase)= min( 1.0, J_inv_adv_coef(iv_iphase) * iv_aux_tensor(iv_iphase))
          !         !Calculate importance of each side
          !         iv_aux_tensor2(iv_iphase) = (1.-iv_aux_tensor(iv_iphase)) + iv_aux_tensor(iv_iphase) * iv_sigma_aver(iv_iphase) * I_adv_coef(iv_iphase)*MASS_CV_I
          !         !iv_aux_tensor2 has to be calculated before since iv_aux_tensor is rewritten!
          !         iv_aux_tensor(iv_iphase) = iv_aux_tensor(iv_iphase) * iv_sigma_aver(iv_iphase) * J_adv_coef(iv_iphase)*MASS_CV_J
          !       end if
          !       !Calculation of the velocity at the GI point
          !       UDGI_ALL(:, iv_iphase) = iv_aux_tensor(iv_iphase) * UDGI_ALL(:, iv_iphase) + iv_aux_tensor2(iv_iphase) * UDGI2_ALL(:, iv_iphase)
          !     end do
          !     !Now apply the permeability to obtain finally UDGI_ALL
          !     if (permeability_jump) then
          !       inv_harmonic_perm = 2.0*inverse((upwnd%inv_permeability(:,:,ele) + upwnd%inv_permeability(:,:,ele2)))
          !       DO iv_iphase = 1,final_phase
          !       !We use the harmonic average of the permeability. Because we have the inverse (and we want the inverse) this is simplified
          !         UDGI_ALL(:, iv_iphase) = matmul(UDGI_ALL(:, iv_iphase), inv_harmonic_perm)
          !       end do
          !     else
          !       DO iv_iphase = 1,final_phase
          !         UDGI_ALL(:, iv_iphase) = matmul(UDGI_ALL(:, iv_iphase), perm%val(:,:,ele))
          !       end do
          !     end if
          !     !Calculation of the coefficients at the GI point
          !     if (not_OLD_VEL) then
          !       do iv_idim = 1, Mdims%ndim
          !         auxR = SUM(perm%val(iv_idim,:,ele))
          !         RSUM = auxR
          !         if (between_elements) RSUM = SUM(perm%val(iv_idim,:,ele2))
          !         do iv_iphase = 1, final_phase
          !           ROW_SUM_INV_VI(iv_idim,iv_iphase)=I_inv_adv_coef(iv_iphase) * auxR
          !           ROW_SUM_INV_VJ(iv_idim,iv_iphase)=J_inv_adv_coef(iv_iphase) * RSUM
          !         end do
          !       end do
          !       IF( between_elements ) then
          !         DO iv_iphase = 1,final_phase
          !           UGI_COEF_ELE_ALL(:, iv_iphase, :) = iv_aux_tensor(iv_iphase)* SPREAD(ROW_SUM_INV_VI(:,iv_iphase), DIM=2, NCOPIES=Mdims%u_nloc)
          !           UGI_COEF_ELE2_ALL(:, iv_iphase, :) = iv_aux_tensor2(iv_iphase) *SPREAD(ROW_SUM_INV_VJ(:,iv_iphase), DIM=2, NCOPIES=Mdims%u_nloc)
          !         END DO
          !       else !same element
          !         DO iv_iphase = 1,final_phase
          !           UGI_COEF_ELE_ALL(:, iv_iphase, :) = iv_aux_tensor(iv_iphase) * SPREAD(ROW_SUM_INV_VI(:,iv_iphase), DIM=2, NCOPIES=Mdims%u_nloc) +&
          !           iv_aux_tensor2(iv_iphase) * SPREAD(ROW_SUM_INV_VJ(:,iv_iphase), DIM=2, NCOPIES=Mdims%u_nloc)
          !         END DO
          !       end if
          !   end if
          END IF Conditional_SELE

          ! ! Define whether flux is incoming or outgoing, depending on direction of flow
          NDOTQ = 0.
          forall (iv_iphase = 1:final_phase, iv_idim = 1:Mdims%ndim)
              NDOTQ(iv_iphase) = NDOTQ(iv_iphase) + CVNORMX_ALL(iv_idim, GI)* UDGI_ALL(iv_idim, iv_iphase)
          end forall
          WHERE ( NDOTQ >= 0. )
              INCOME = 0.
          ELSE WHERE
              INCOME = 1.
          END WHERE
          ! Calculate NDOTQNEW from NDOTQ
          if (is_P0DGP1) then
              NDOTQNEW = NDOTQ
              forall (iv_iphase = 1:final_phase, iv_idim = 1:Mdims%ndim)
                  NDOTQNEW(iv_iphase) = NDOTQNEW(iv_iphase) + CVNORMX_ALL(iv_idim, GI)* UGI_COEF_ELE_ALL(iv_idim, iv_iphase,1)*&
                      ( LOC_U(iv_idim, iv_iphase,1)-LOC_NU(iv_idim, iv_iphase,1))
              end forall
              ! NDOTQNEW = NDOTQ + matmul(CVNORMX_ALL(:, GI), UGI_COEF_ELE_ALL(:, :,1)*&
              !     ( LOC_U(:,:,1)-LOC_NU(:,:,1)))
          else
              do iv_iphase = 1,final_phase
                  NDOTQNEW(iv_iphase) = NDOTQ(iv_iphase) + dot_product(matmul( CVNORMX_ALL(:, GI), UGI_COEF_ELE_ALL(:, iv_iphase,:)*&
                      ( LOC_U(:,iv_iphase,:)-LOC_NU(:,iv_iphase,:))), CV_funs%sufen( :, GI ))
              end do
          end if
              ! IF( between_elements) THEN
              !     ! We have a discontinuity between elements so integrate along the face...
              !     DO iv_u_skloc = 1, Mdims%u_snloc
              !         iv_u_kloc = U_SLOC2LOC(iv_u_skloc)
              !         iv_u_kloc2 = U_OTHER_LOC( iv_u_kloc )
              !         DO iv_idim = 1, Mdims%ndim
              !             NDOTQNEW=NDOTQNEW + CV_funs%sufen( iv_u_kloc, GI ) * UGI_COEF_ELE2_ALL(iv_idim, :,iv_u_kloc2) &
              !                 * ( LOC2_U(iv_idim,:, iv_u_kloc ) - LOC2_NU(iv_idim,:,iv_u_kloc ) ) * CVNORMX_ALL(iv_idim, GI)
              !         END DO
              !     END DO
              ! END IF
          RETURN
      END SUBROUTINE GET_INT_VEL_POROUS_VEL

  END SUBROUTINE SATURATION_ASSEMB


end module cv_advection
