!    Copyright (C) 2006 Imperial College London and others.
!
!    Please see the AUTHORS file in the main source directory for a full list
!    of copyright holders.
!
!    Prof. C Pain
!    Applied Modelling and Computation Group
!    Department of Earth Science and Engineering
!    Imperial College London
!
!    amcgsoftware@imperial.ac.uk
!
!    This library is free software; you can redistribute it and/or
!    modify it under the terms of the GNU Lesser General Public
!    License as published by the Free Software Foundation,
!    version 2.1 of the License.
!
!    This library is distributed in the hope that it will be useful,
!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
!    Lesser General Public License for more details.
!
!    You should have received a copy of the GNU Lesser General Public
!    License along with this library; if not, write to the Free Software
!    Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307
!    USA

#include "fdebug.h"

module interpolation_manager

  use fldebug
  use spud
  use global_parameters, only : OPTION_PATH_LEN, periodic_boundary_option_path,&
      FIELD_NAME_LEN
  use futils, only: int2str
  use linked_lists
  use element_numbering, only: ELEMENT_LAGRANGIAN
  use elements
  use supermesh_construction
  use intersection_finder_module
  use fields
  use state_module
  use field_options
  use vtk_interfaces
  use interpolation_module
  use conservative_interpolation_module
  use dg_interpolation_module
  use tictoc
  use boundary_conditions_from_options
  use populate_state_module
  use geostrophic_pressure
  use pseudo_consistent_interpolation

  implicit none

  private

  public :: interpolate, interpolation_manager_check_options
  public :: capture_thermal_projection_weight, capture_solid_projection_weight
  public :: capture_storage_projection_weight
  
  interface collect_fields_to_interpolate
    module procedure collect_fields_to_interpolate_single_state, collect_fields_to_interpolate_multiple_states
  end interface

contains

  subroutine interpolate(states_old, states_new, map, only_owned, weight_A, weight_A_total, &
                         weight_A_thermal, weight_A_solid, weight_A_storage)
    !! OK! We need to figure out what algorithm to use when and where.
    type(state_type), dimension(:), intent(inout) :: states_old, states_new
    !! Map from new nodes to old elements
    integer, dimension(:), optional, intent(in) :: map
    !! Only interpolate in owned nodes
    logical, optional, intent(in) :: only_owned
    real, dimension(:), optional, intent(in) :: weight_A
    real, dimension(:), optional, intent(in) :: weight_A_total
    real, dimension(:), optional, intent(in) :: weight_A_thermal
    real, dimension(:), optional, intent(in) :: weight_A_solid
    real, dimension(:), optional, intent(in) :: weight_A_storage

    ! The fields organised by mesh:
    type(state_type), dimension(:), allocatable :: meshes_old, meshes_new
    ! For periodic interpolation, we need to interpolate the unwrapped fields,
    ! but keep the periodic fields too
    type(state_type), dimension(:), allocatable :: periodic_new
    ! Within each mesh, the fields organised by algorithm.
    type(state_type), dimension(:), allocatable :: alg_old, alg_new

    integer :: state, state_cnt, mesh
    integer :: mesh_cnt
    character(len=FIELD_NAME_LEN) :: mesh_name

    type(scalar_field), pointer :: field_s, p_field_s
    type(vector_field), pointer :: field_v, p_field_v
    type(tensor_field), pointer :: field_t, p_field_t
    integer :: field

    character(len=255), dimension(9), parameter :: algorithms = (/&
                       & "consistent_interpolation       ", &
                       & "pseudo_consistent_interpolation", &
                       & "interpolation_galerkin         ", &
                       & "interpolation_galerkin_weighted", &
                       & "interpolation_galerkin_wtotal  ", &
                       & "interpolation_galerkin_wthermal", &
                       & "interpolation_galerkin_wsolid  ", &
                       & "interpolation_galerkin_wstorage", &
                       & "grandy_interpolation           " /)
    integer :: alg_cnt, alg

    type(mesh_type), pointer :: old_mesh, new_mesh
    type(vector_field) :: old_pos, new_pos
    type(ilist), dimension(:), allocatable :: map_BA

    logical :: all_consistent_interpolation, all_linear_meshes, &
      any_periodic_meshes
    type(element_type), pointer :: field_shape

    integer :: no_fields

    integer :: stat

    ewrite(1, *) "In interpolate"

    call initialise_geostrophic_interpolation(states_old, states_new)

    mesh_cnt = option_count("/geometry/mesh")
    allocate(meshes_old(mesh_cnt))
    allocate(meshes_new(mesh_cnt))
    allocate(periodic_new(mesh_cnt))
    allocate(alg_old(mesh_cnt))
    allocate(alg_new(mesh_cnt))
    alg_cnt = size(algorithms)
    state_cnt = size(states_old)
    assert(size(states_old) == size(states_new))

    ! First thing: check the usual case. If all field request consistent
    ! interpolation, and all fields are on linear meshes, the just pass over to
    ! linear interpolation

    all_consistent_interpolation = .true.
    all_linear_meshes = .true.
    any_periodic_meshes = .false.

    consistent_linear_state_loop: do state=1,state_cnt
      do field=1,scalar_field_count(states_old(state))
        field_s => extract_scalar_field(states_old(state), field)
        ! If the field has no option path, assume consistent interpolation
        if(len_trim(field_s%option_path) /= 0) then
          all_consistent_interpolation = all_consistent_interpolation &
            .and. have_option(trim(complete_field_path(  &
               field_s%option_path, stat=stat)) // "/consistent_interpolation")

          field_shape => ele_shape(field_s, 1)
          all_linear_meshes = all_linear_meshes .and. (field_shape%degree == 1) .and. &
                              (field_shape%numbering%type==ELEMENT_LAGRANGIAN)
          any_periodic_meshes = any_periodic_meshes .or. mesh_periodic(field_s)
        end if
      end do

      do field=1,vector_field_count(states_old(state))
        field_v => extract_vector_field(states_old(state), field)
        ! If the field has no option path, assume consistent interpolation
        if(len_trim(field_v%option_path) /= 0) then
          if (len_trim(field_v%name) >= len_trim("Coordinate")) then
            if (field_v%name(len_trim(field_v%name)-10+1:) == trim("Coordinate")) then
              cycle
            end if
          end if

          all_consistent_interpolation = all_consistent_interpolation &
            .and. have_option(trim(complete_field_path( &
               field_v%option_path, stat=stat)) // "/consistent_interpolation")

          field_shape => ele_shape(field_v, 1)
          all_linear_meshes = all_linear_meshes .and. (field_shape%degree == 1) .and. &
                              (field_shape%numbering%type==ELEMENT_LAGRANGIAN)
          any_periodic_meshes = any_periodic_meshes .or. mesh_periodic(field_v)
        end if
      end do

      do field=1,tensor_field_count(states_old(state))
        field_t => extract_tensor_field(states_old(state), field)
        ! If the field has no option path, assume consistent interpolation
        if(len_trim(field_t%option_path) /= 0) then

          all_consistent_interpolation = all_consistent_interpolation &
            .and. have_option(trim(complete_field_path( &
               field_t%option_path, stat=stat)) // "/consistent_interpolation")

          field_shape => ele_shape(field_t, 1)
          all_linear_meshes = all_linear_meshes .and. (field_shape%degree == 1) .and. &
                              (field_shape%numbering%type==ELEMENT_LAGRANGIAN)
          any_periodic_meshes = any_periodic_meshes .or. mesh_periodic(field_t)
        end if
      end do

    end do consistent_linear_state_loop

    if(all_consistent_interpolation &
      .and. all_linear_meshes .and. .not. any_periodic_meshes) then
      ewrite(2, *) "All fields are on linear meshes and use consistent interpolation"

      call tictoc_clear(TICTOC_ID_INTERPOLATION)
      call tic(TICTOC_ID_INTERPOLATION)

      ! Assuming here that "map" is for the linear mesh
      call linear_interpolate_states(states_old, states_new, map = map, only_owned=only_owned)

      call toc(TICTOC_ID_INTERPOLATION)
      call tictoc_report(2, TICTOC_ID_INTERPOLATION)

      ewrite(1, *) "Exiting interpolate"

      return
    end if

    ewrite(2, *) "Not all fields are on linear meshes and use consistent interpolation"
    ewrite(2, *) "Gathering fields for more general interpolation"

    old_pos = extract_vector_field(states_old(1), "Coordinate")
    new_pos = extract_vector_field(states_new(1), "Coordinate")

    ! OK! So we have some work to do.
    ! First, let's organise the fields according to what mesh
    ! they are on.
    do mesh=1,mesh_cnt

      call get_option("/geometry/mesh["//int2str(mesh-1)//"]/name", mesh_name)

      do state=1,state_cnt
        do field=1,scalar_field_count(states_old(state))
          field_s => extract_scalar_field(states_old(state), field)
          if(.not. has_scalar_field(states_new(state), field_s%name)) then
            ewrite(0, *) "Warning: Cannot interpolate field " // trim(field_s%name) // " - no target"
            cycle
          end if
          if (trim(field_s%mesh%name) == trim(mesh_name)) then
            ! we need to append the state name here to make this safe for
            ! multi-material_phase/state... let's just hope you aren't going
            ! to try to pull this out of state by its name!
            call insert(meshes_old(mesh), field_s, trim(states_new(state)%name)//"::"//trim(field_s%name))
            field_s => extract_scalar_field(states_new(state), trim(field_s%name))
            ! we need to append the state name here to make this safe for
            ! multi-material_phase/state... let's just hope you aren't going
            ! to try to pull this out of state by its name!
            call insert(meshes_new(mesh), field_s, trim(states_new(state)%name)//"::"//trim(field_s%name))
          end if
        end do

        do field=1,vector_field_count(states_old(state))
          field_v => extract_vector_field(states_old(state), field)
          if(.not. has_vector_field(states_new(state), field_v%name)) then
            ewrite(0, *) "Warning: Cannot interpolate field " // trim(field_v%name) // " - no target"
            cycle
          end if
          if (trim(field_v%mesh%name) == trim(mesh_name)) then
            if (field_v%name=="Coordinate" .or. field_v%name==trim(mesh_name)//"Coordinate") cycle
            ! we need to append the state name here to make this safe for
            ! multi-material_phase/state... let's just hope you aren't going
            ! to try to pull this out of state by its name!
            call insert(meshes_old(mesh), field_v, trim(states_new(state)%name)//"::"//trim(field_v%name))
            field_v => extract_vector_field(states_new(state), trim(field_v%name))
            ! we need to append the state name here to make this safe for
            ! multi-material_phase/state... let's just hope you aren't going
            ! to try to pull this out of state by its name!
            call insert(meshes_new(mesh), field_v, trim(states_new(state)%name)//"::"//trim(field_v%name))
          end if
        end do

        do field=1,tensor_field_count(states_old(state))
          field_t => extract_tensor_field(states_old(state), field)
          if(.not. has_tensor_field(states_new(state), field_t%name)) then
            ewrite(0, *) "Warning: Cannot interpolate field " // trim(field_t%name) // " - no target"
            cycle
            end if
          if (trim(field_t%mesh%name) == trim(mesh_name)) then
            ! we need to append the state name here to make this safe for
            ! multi-material_phase/state... let's just hope you aren't going
            ! to try to pull this out of state by its name!
            call insert(meshes_old(mesh), field_t, trim(states_new(state)%name)//"::"//trim(field_t%name))
            field_t => extract_tensor_field(states_new(state), trim(field_t%name))
            ! we need to append the state name here to make this safe for
            ! multi-material_phase/state... let's just hope you aren't going
            ! to try to pull this out of state by its name!
            call insert(meshes_new(mesh), field_t, trim(states_new(state)%name)//"::"//trim(field_t%name))
          end if
        end do

      end do

      old_mesh => extract_mesh(states_old(1), trim(mesh_name))
      call insert(meshes_old(mesh), old_mesh, "Mesh")

      new_mesh => extract_mesh(states_new(1), trim(mesh_name))
      call insert(meshes_new(mesh), new_mesh, "Mesh")

      call insert(meshes_old(mesh), old_pos, "Coordinate")
      call insert(meshes_new(mesh), new_pos, "Coordinate")

      if (mesh_periodic(new_mesh)) then

        ! Nice work, soldier! Now if the mesh is periodic we need to expand the mesh in the plane,
        ! as if we've adapted the domain edges won't match up, will they?

        ! first we keep a copy of meshes_new
        do field=1,scalar_field_count(meshes_new(mesh))
          field_s => extract_scalar_field(meshes_new(mesh), field)
          call insert(periodic_new(mesh), field_s, trim(field_s%name))
        end do

        do field=1,vector_field_count(meshes_new(mesh))
          field_v => extract_vector_field(meshes_new(mesh), field)
          call insert(periodic_new(mesh), field_v, trim(field_v%name))
        end do

        do field=1,tensor_field_count(meshes_new(mesh))
          field_t => extract_tensor_field(meshes_new(mesh), field)
          call insert(periodic_new(mesh), field_t, trim(field_t%name))
        end do

        ! create an expanded, non-periodic version of meshes_old
        ! and a non-periodic version of meshes_new, and remap all fields
        ! to it
        call prepare_periodic_states_for_interpolation(meshes_old(mesh), meshes_new(mesh))
      end if

    end do

    ! Great! Now let's loop over the fields associated with each mesh
    ! and group them by algorithm.

    alg_loop: do alg = 1, alg_cnt
      ewrite(2, *) "  Considering algorithm " // trim(algorithms(alg))

      call tictoc_clear(TICTOC_ID_INTERPOLATION)
      call tic(TICTOC_ID_INTERPOLATION)

      select case(trim(algorithms(alg)))
        case("consistent_interpolation")
          do mesh = 1, mesh_cnt
            call get_option("/geometry/mesh[" // int2str(mesh - 1) // "]/name", mesh_name)
            old_mesh => extract_mesh(states_old(1), trim(mesh_name))
            new_mesh => extract_mesh(states_new(1), trim(mesh_name))
            old_pos = extract_vector_field(meshes_old(mesh), "Coordinate")
            new_pos = extract_vector_field(meshes_new(mesh), "Coordinate")

            call insert(alg_old(mesh), old_mesh, "Mesh")
            call insert(alg_new(mesh), new_mesh, "Mesh")
            call insert(alg_old(mesh), old_pos, "Coordinate")
            call insert(alg_new(mesh), new_pos, "Coordinate")

            call collect_fields_to_interpolate(interpolate_field_consistent, meshes_new(mesh), meshes_old(mesh), alg_new(mesh), alg_old(mesh))

            if(field_count(alg_old(mesh)) > 1) then
              if(present(map)) then
                ! Cannot assume here that "map" applies for new_mesh (as
                ! new_mesh may have any degree)
                if(size(map) == node_count(new_mesh)) then
                  call linear_interpolation(alg_old(mesh), alg_new(mesh), map = map, only_owned=only_owned)
                else
                  call linear_interpolation(alg_old(mesh), alg_new(mesh), only_owned=only_owned)
                end if
              else
                call linear_interpolation(alg_old(mesh), alg_new(mesh), only_owned=only_owned)
              end if
            end if

            call deallocate(alg_old(mesh))
            call deallocate(alg_new(mesh))
          end do
        case("pseudo_consistent_interpolation")
          do mesh = 1, mesh_cnt
            call get_option("/geometry/mesh[" // int2str(mesh - 1) // "]/name", mesh_name)
            old_mesh => extract_mesh(states_old(1), trim(mesh_name))
            new_mesh => extract_mesh(states_new(1), trim(mesh_name))
            old_pos = extract_vector_field(meshes_old(mesh), "Coordinate")
            new_pos = extract_vector_field(meshes_new(mesh), "Coordinate")

            call insert(alg_old(mesh), old_mesh, "Mesh")
            call insert(alg_new(mesh), new_mesh, "Mesh")
            call insert(alg_old(mesh), old_pos, "Coordinate")
            call insert(alg_new(mesh), new_pos, "Coordinate")

            call collect_fields_to_interpolate(interpolate_field_pseudo_consistent, meshes_new(mesh), meshes_old(mesh), alg_new(mesh), alg_old(mesh))

            if(field_count(alg_old(mesh)) > 1) then
              call pseudo_consistent_interpolate(alg_old(mesh), alg_new(mesh))
            end if

            call deallocate(alg_old(mesh))
            call deallocate(alg_new(mesh))
          end do
        case("interpolation_galerkin")
          if(.not. allocated(map_BA)) then
            allocate(map_BA(ele_count(new_pos)))
            map_BA = intersection_finder(new_pos, old_pos)
          end if

          do mesh = 1, mesh_cnt
            call get_option("/geometry/mesh[" // int2str(mesh - 1) // "]/name", mesh_name)
            old_mesh => extract_mesh(states_old(1), trim(mesh_name))
            new_mesh => extract_mesh(states_new(1), trim(mesh_name))
            old_pos = extract_vector_field(meshes_old(mesh), "Coordinate")
            new_pos = extract_vector_field(meshes_new(mesh), "Coordinate")

            call insert(alg_old(mesh), old_mesh, "Mesh")
            call insert(alg_new(mesh), new_mesh, "Mesh")
            call insert(alg_old(mesh), old_pos, "Coordinate")
            call insert(alg_new(mesh), new_pos, "Coordinate")
          end do

          call collect_fields_to_interpolate(interpolate_field_galerkin_projection, meshes_new, meshes_old, alg_new, alg_old)

          no_fields = 0
          do mesh = 1, mesh_cnt
            no_fields = no_fields + field_count(alg_old(mesh))
          end do
          if(no_fields > mesh_cnt) then ! there will always be a Coordinate per mesh
            assert(allocated(map_BA))
            call interpolation_galerkin(alg_old, alg_new, map_BA = map_BA)
          end if

          do mesh=1,mesh_cnt
            call deallocate(alg_old(mesh))
            call deallocate(alg_new(mesh))
          end do
        case("interpolation_galerkin_weighted")
          ! Same supermesh machinery as interpolation_galerkin, but the projection is weighted so that the integral of weight times field is what survives the adapt.
          ! Fields are excluded from the plain galerkin group, so they get their own mass matrix.
          if(present(weight_A)) then
            if(.not. allocated(map_BA)) then
              allocate(map_BA(ele_count(new_pos)))
              map_BA = intersection_finder(new_pos, old_pos)
            end if

            do mesh = 1, mesh_cnt
              call get_option("/geometry/mesh[" // int2str(mesh - 1) // "]/name", mesh_name)
              old_mesh => extract_mesh(states_old(1), trim(mesh_name))
              new_mesh => extract_mesh(states_new(1), trim(mesh_name))
              old_pos = extract_vector_field(meshes_old(mesh), "Coordinate")
              new_pos = extract_vector_field(meshes_new(mesh), "Coordinate")

              call insert(alg_old(mesh), old_mesh, "Mesh")
              call insert(alg_new(mesh), new_mesh, "Mesh")
              call insert(alg_old(mesh), old_pos, "Coordinate")
              call insert(alg_new(mesh), new_pos, "Coordinate")
            end do

            call collect_fields_to_interpolate(interpolate_field_galerkin_weighted, meshes_new, meshes_old, alg_new, alg_old)

            no_fields = 0
            do mesh = 1, mesh_cnt
              no_fields = no_fields + field_count(alg_old(mesh))
            end do
            if(no_fields > mesh_cnt) then ! there will always be a Coordinate per mesh
              assert(allocated(map_BA))
              if(size(weight_A) /= ele_count(old_pos)) then
                ewrite(-1,*) "size(weight_A) = ", size(weight_A), " ele_count(old_pos) = ", ele_count(old_pos)
                FLExit("The conservation weight must carry one value per old element")
              end if
              call interpolation_galerkin(alg_old, alg_new, map_BA = map_BA, weight_A = weight_A)
            end if

            do mesh=1,mesh_cnt
              call deallocate(alg_old(mesh))
              call deallocate(alg_new(mesh))
            end do
          else
            ! No weight was supplied. A field that asked for this algorithm would then be interpolated by nothing at all and would silently keep uninitialised values, so check the option paths directly and stop if any field wants it.
            no_fields = 0
            do state = 1, state_cnt
              do field = 1, scalar_field_count(states_old(state))
                field_s => extract_scalar_field(states_old(state), field)
                if(interpolate_field_galerkin_weighted(field_s%option_path)) no_fields = no_fields + 1
              end do
            end do
            if(no_fields > 0) then
              ewrite(-1,*) "Fields requesting the weighted Galerkin projection: ", no_fields
              FLExit("A field asked for the weighted Galerkin projection but no conservation weight was supplied")
            end if
          end if
        case("interpolation_galerkin_wtotal")
          ! Same machinery as interpolation_galerkin_weighted but against the total porosity.
          ! The saturation family lands here when porosity_total is defined, because its accumulation term in cv-adv-dif then uses the total rather than the effective porosity, and the projection must conserve the measure the equations use.
          ! Tracers stay in the effective porosity group, matching their accumulation term.
          if(present(weight_A_total)) then
            if(.not. allocated(map_BA)) then
              allocate(map_BA(ele_count(new_pos)))
              map_BA = intersection_finder(new_pos, old_pos)
            end if

            do mesh = 1, mesh_cnt
              call get_option("/geometry/mesh[" // int2str(mesh - 1) // "]/name", mesh_name)
              old_mesh => extract_mesh(states_old(1), trim(mesh_name))
              new_mesh => extract_mesh(states_new(1), trim(mesh_name))
              old_pos = extract_vector_field(meshes_old(mesh), "Coordinate")
              new_pos = extract_vector_field(meshes_new(mesh), "Coordinate")

              call insert(alg_old(mesh), old_mesh, "Mesh")
              call insert(alg_new(mesh), new_mesh, "Mesh")
              call insert(alg_old(mesh), old_pos, "Coordinate")
              call insert(alg_new(mesh), new_pos, "Coordinate")
            end do

            call collect_fields_to_interpolate(interpolate_field_galerkin_weighted_total, meshes_new, meshes_old, alg_new, alg_old)

            no_fields = 0
            do mesh = 1, mesh_cnt
              no_fields = no_fields + field_count(alg_old(mesh))
            end do
            if(no_fields > mesh_cnt) then ! there will always be a Coordinate per mesh
              assert(allocated(map_BA))
              if(size(weight_A_total) /= ele_count(old_pos)) then
                ewrite(-1,*) "size(weight_A_total) = ", size(weight_A_total), " ele_count(old_pos) = ", ele_count(old_pos)
                FLExit("The total porosity weight must carry one value per old element")
              end if
              call interpolation_galerkin(alg_old, alg_new, map_BA = map_BA, weight_A = weight_A_total)
            end if

            do mesh=1,mesh_cnt
              call deallocate(alg_old(mesh))
              call deallocate(alg_new(mesh))
            end do
          else
            ! No total weight was supplied: same defensive stop as the effective weight above
            no_fields = 0
            do state = 1, state_cnt
              do field = 1, scalar_field_count(states_old(state))
                field_s => extract_scalar_field(states_old(state), field)
                if(interpolate_field_galerkin_weighted_total(field_s%option_path)) no_fields = no_fields + 1
              end do
            end do
            if(no_fields > 0) then
              ewrite(-1,*) "Fields requesting the total porosity weighted projection: ", no_fields
              FLExit("A field asked for the total porosity weighted projection but no weight was supplied")
            end if
          end if
        case("interpolation_galerkin_wthermal")
          if(.not. allocated(map_BA)) then
            allocate(map_BA(ele_count(new_pos)))
            map_BA = intersection_finder(new_pos, old_pos)
          end if

          do mesh = 1, mesh_cnt
            call get_option("/geometry/mesh[" // int2str(mesh - 1) // "]/name", mesh_name)
            old_mesh => extract_mesh(states_old(1), trim(mesh_name))
            new_mesh => extract_mesh(states_new(1), trim(mesh_name))
            old_pos = extract_vector_field(meshes_old(mesh), "Coordinate")
            new_pos = extract_vector_field(meshes_new(mesh), "Coordinate")

            call insert(alg_old(mesh), old_mesh, "Mesh")
            call insert(alg_new(mesh), new_mesh, "Mesh")
            call insert(alg_old(mesh), old_pos, "Coordinate")
            call insert(alg_new(mesh), new_pos, "Coordinate")
          end do

          call collect_fields_to_interpolate(interpolate_field_galerkin_weighted_thermal, meshes_new, meshes_old, alg_new, alg_old)

          no_fields = 0
          do mesh = 1, mesh_cnt
            no_fields = no_fields + field_count(alg_old(mesh))
          end do
          if(no_fields > mesh_cnt) then ! there will always be a Coordinate per mesh
            assert(allocated(map_BA))
            if(.not. weight_supplied(weight_A_thermal)) then
              FLExit("Temperature asked for the heat capacity weighted projection but no thermal weight reached interpolate")
            end if
            if(size(weight_A_thermal) /= ele_count(old_pos)) then
              ewrite(-1,*) "size(weight_A_thermal) = ", size(weight_A_thermal), &
                & " ele_count(old_pos) = ", ele_count(old_pos)
              FLExit("The thermal weight must carry one value per old element")
            end if
            call interpolation_galerkin(alg_old, alg_new, map_BA = map_BA, weight_A = weight_A_thermal)
          end if

          do mesh=1,mesh_cnt
            call deallocate(alg_old(mesh))
            call deallocate(alg_new(mesh))
          end do
        case("interpolation_galerkin_wsolid")
          ! Solid metal tracers live in the rock: the projection conserves int (1-phi)*rho_rock*C dV
          if(.not. allocated(map_BA)) then
            allocate(map_BA(ele_count(new_pos)))
            map_BA = intersection_finder(new_pos, old_pos)
          end if

          do mesh = 1, mesh_cnt
            call get_option("/geometry/mesh[" // int2str(mesh - 1) // "]/name", mesh_name)
            old_mesh => extract_mesh(states_old(1), trim(mesh_name))
            new_mesh => extract_mesh(states_new(1), trim(mesh_name))
            old_pos = extract_vector_field(meshes_old(mesh), "Coordinate")
            new_pos = extract_vector_field(meshes_new(mesh), "Coordinate")

            call insert(alg_old(mesh), old_mesh, "Mesh")
            call insert(alg_new(mesh), new_mesh, "Mesh")
            call insert(alg_old(mesh), old_pos, "Coordinate")
            call insert(alg_new(mesh), new_pos, "Coordinate")
          end do

          call collect_fields_to_interpolate(interpolate_field_galerkin_weighted_solid, meshes_new, meshes_old, alg_new, alg_old)

          no_fields = 0
          do mesh = 1, mesh_cnt
            no_fields = no_fields + field_count(alg_old(mesh))
          end do
          if(no_fields > mesh_cnt) then ! there will always be a Coordinate per mesh
            assert(allocated(map_BA))
            if(.not. weight_supplied(weight_A_solid)) then
              FLExit("A solid metal tracer asked for the rock weighted projection but no solid weight reached interpolate")
            end if
            if(size(weight_A_solid) /= ele_count(old_pos)) then
              ewrite(-1,*) "size(weight_A_solid) = ", size(weight_A_solid), &
                & " ele_count(old_pos) = ", ele_count(old_pos)
              FLExit("The solid weight must carry one value per old element")
            end if
            call interpolation_galerkin(alg_old, alg_new, map_BA = map_BA, weight_A = weight_A_solid)
          end if

          do mesh=1,mesh_cnt
            call deallocate(alg_old(mesh))
            call deallocate(alg_new(mesh))
          end do
        case("interpolation_galerkin_wstorage")
          ! Pressure of a porous medium, weighted with the storage
          if(.not. allocated(map_BA)) then
            allocate(map_BA(ele_count(new_pos)))
            map_BA = intersection_finder(new_pos, old_pos)
          end if

          do mesh = 1, mesh_cnt
            call get_option("/geometry/mesh[" // int2str(mesh - 1) // "]/name", mesh_name)
            old_mesh => extract_mesh(states_old(1), trim(mesh_name))
            new_mesh => extract_mesh(states_new(1), trim(mesh_name))
            old_pos = extract_vector_field(meshes_old(mesh), "Coordinate")
            new_pos = extract_vector_field(meshes_new(mesh), "Coordinate")

            call insert(alg_old(mesh), old_mesh, "Mesh")
            call insert(alg_new(mesh), new_mesh, "Mesh")
            call insert(alg_old(mesh), old_pos, "Coordinate")
            call insert(alg_new(mesh), new_pos, "Coordinate")
          end do

          call collect_fields_to_interpolate(interpolate_field_galerkin_weighted_storage, meshes_new, meshes_old, alg_new, alg_old)

          no_fields = 0
          do mesh = 1, mesh_cnt
            no_fields = no_fields + field_count(alg_old(mesh))
          end do
          if(no_fields > mesh_cnt) then ! there will always be a Coordinate per mesh
            assert(allocated(map_BA))
            if(.not. weight_supplied(weight_A_storage)) then
              FLExit("The Pressure asked for the storage weighted projection but no storage weight reached interpolate")
            end if
            if(size(weight_A_storage) /= ele_count(old_pos)) then
              ewrite(-1,*) "size(weight_A_storage) = ", size(weight_A_storage), &
                & " ele_count(old_pos) = ", ele_count(old_pos)
              FLExit("The storage weight must carry one value per old element")
            end if
            call interpolation_galerkin(alg_old, alg_new, map_BA = map_BA, weight_A = weight_A_storage)
          end if

          do mesh=1,mesh_cnt
            call deallocate(alg_old(mesh))
            call deallocate(alg_new(mesh))
          end do
        case("grandy_interpolation")
          if(.not. allocated(map_BA)) then
            allocate(map_BA(ele_count(new_pos)))
            map_BA = intersection_finder(new_pos, old_pos)
          end if

          do mesh = 1, mesh_cnt
            call get_option("/geometry/mesh[" // int2str(mesh - 1) // "]/name", mesh_name)
            old_mesh => extract_mesh(states_old(1), trim(mesh_name))
            new_mesh => extract_mesh(states_new(1), trim(mesh_name))
            old_pos = extract_vector_field(meshes_old(mesh), "Coordinate")
            new_pos = extract_vector_field(meshes_new(mesh), "Coordinate")

            call insert(alg_old(mesh), old_mesh, "Mesh")
            call insert(alg_new(mesh), new_mesh, "Mesh")
            call insert(alg_old(mesh), old_pos, "Coordinate")
            call insert(alg_new(mesh), new_pos, "Coordinate")
          end do

          call collect_fields_to_interpolate(interpolate_field_grandy_interpolation, meshes_new, meshes_old, alg_new, alg_old)

          no_fields = 0
          do mesh = 1, mesh_cnt
            no_fields = no_fields + field_count(alg_old(mesh))
          end do
          if(no_fields > mesh_cnt) then ! there will always be a Coordinate per mesh
            assert(allocated(map_BA))
            call grandy_projection(alg_old, alg_new, map_BA = map_BA)
          end if

          do mesh=1,mesh_cnt
            call deallocate(alg_old(mesh))
            call deallocate(alg_new(mesh))
          end do

        case("no_interpolation")
          ! nothing to be done obviously
        case default
          FLAbort("Unrecognised interpolation algorithm")
      end select

      call toc(TICTOC_ID_INTERPOLATION)
      call tictoc_report(2, TICTOC_ID_INTERPOLATION)

    end do alg_loop

    if (any_periodic_meshes) then
      do mesh=1,mesh_cnt
        call get_option("/geometry/mesh["//int2str(mesh-1)//"]/name", mesh_name)
        old_mesh => extract_mesh(states_old(1), trim(mesh_name))

        if (.not. mesh_periodic(old_mesh)) cycle

        ! If we are periodic, we have interpolated the unwrapped version
        ! So let's remap to the periodic one we actually need
        do field=1,scalar_field_count(meshes_new(mesh))
          field_s => extract_scalar_field(meshes_new(mesh), field)
          p_field_s => extract_scalar_field(periodic_new(mesh), trim(field_s%name))
          assert(trim(field_s%name) == trim(p_field_s%name))
          call remap_field(field_s, p_field_s, stat=stat)
        end do

        do field=1,vector_field_count(meshes_new(mesh))
          field_v => extract_vector_field(meshes_new(mesh), field)
          if (trim(field_v%name) == "Coordinate") cycle
          p_field_v => extract_vector_field(periodic_new(mesh), trim(field_v%name))
          assert(trim(field_v%name) == trim(p_field_v%name))
          call remap_field(field_v, p_field_v, stat=stat)
        end do

        do field=1,tensor_field_count(meshes_new(mesh))
          field_t => extract_tensor_field(meshes_new(mesh), field)
          p_field_t => extract_tensor_field(periodic_new(mesh), trim(field_t%name))
          assert(trim(field_t%name) == trim(p_field_t%name))
          call remap_field(field_t, p_field_t, stat=stat)
        end do

        call deallocate(periodic_new(mesh))
      end do
    end if

    do mesh=1, mesh_cnt
      call deallocate(meshes_old(mesh))
      call deallocate(meshes_new(mesh))
    end do

    deallocate(meshes_old)
    deallocate(meshes_new)
    deallocate(periodic_new)

    deallocate(alg_old)
    deallocate(alg_new)

    if(allocated(map_BA)) then
      call deallocate(map_BA)
      deallocate(map_BA)
    end if

    call finalise_geostrophic_interpolation(states_new)

    ewrite(1, *) "Exiting interpolate"

  end subroutine interpolate

  function interpolate_field_consistent(option_path) result(interpolate)
    character(len = *), intent(in) :: option_path

    logical :: interpolate

    integer :: stat

    interpolate = .false.
    if(len_trim(option_path) == 0) then
      interpolate = .true.
    else if(have_option(trim(complete_field_path(option_path, stat = stat)) // "/consistent_interpolation")) then
      interpolate = .true.
    end if

  end function interpolate_field_consistent

  function interpolate_field_pseudo_consistent(option_path) result(interpolate)
    character(len = *), intent(in) :: option_path

    logical :: interpolate

    integer :: stat

    interpolate = .false.
    if(have_option(trim(complete_field_path(option_path, stat = stat)) // "/pseudo_consistent_interpolation")) then
      interpolate = .true.
    end if

  end function interpolate_field_pseudo_consistent

  function interpolate_field_galerkin_projection(option_path) result(interpolate)
    character(len = *), intent(in) :: option_path

    logical :: interpolate

    character(len = OPTION_PATH_LEN) :: base_path
    integer :: stat

    interpolate = .false.
    if(len_trim(option_path) == 0) return

    base_path = trim(complete_field_path(option_path, stat = stat))

    ! A field claimed by the weighted projection must not also be claimed here, otherwise it would be interpolated twice.
    ! The two selectors are complementary by construction.
    interpolate = have_option(trim(base_path) // "/galerkin_projection") &
      & .and. .not. have_option(trim(base_path) // "/galerkin_projection/supermesh_free") &
      & .and. .not. interpolate_field_galerkin_weighted(option_path) &
      & .and. .not. interpolate_field_galerkin_weighted_total(option_path) &
      & .and. .not. interpolate_field_galerkin_weighted_thermal(option_path) &
      & .and. .not. interpolate_field_galerkin_weighted_solid(option_path) &
      & .and. .not. interpolate_field_galerkin_weighted_storage(option_path)

  end function interpolate_field_galerkin_projection

  function interpolate_field_galerkin_weighted(option_path) result(interpolate)
    !!< Selects the fields that want the weighted Galerkin projection.
    !!< The mechanism is switched on globally, following the pattern of the other adapt mass
    !!< conservation options, and covers the same field families that the nodal scaling covered.
    !!< A field that matches nothing here simply receives the plain projection (a safe fallback rather than a silent loss of the field)
    !!< @author Meissam Bahlali
    character(len = *), intent(in) :: option_path

    logical :: interpolate

    character(len = OPTION_PATH_LEN) :: base_path
    character(len = FIELD_NAME_LEN) :: field_name
    integer :: stat

    interpolate = .false.
    if(len_trim(option_path) == 0) return
    if(have_option("/numerical_methods/disable_all_conservative_adaptivity")) return
    ! The weight is the porosity, so a model without porous media has nothing to carry.
    if(.not. have_option("/porous_media/scalar_field::Porosity")) return

    base_path = trim(complete_field_path(option_path, stat = stat))

    ! Only the continuous supermesh projection carries the weight.
    if(.not. have_option(trim(base_path) // "/galerkin_projection/continuous")) return
    if(have_option(trim(base_path) // "/galerkin_projection/supermesh_free")) return

    ! Well-block phases are excluded: their pore space is the pipe, not the rock.
    if(.not. field_phase_in_first_pressure_block(option_path)) return

    field_name = field_name_from_option_path(option_path)
    interpolate = field_family_is_mass_conserved(field_name)

  end function interpolate_field_galerkin_weighted

  function interpolate_field_galerkin_weighted_total(option_path) result(interpolate)
    !!< Selects the saturation family for projection against the total porosity.
    !!< Active only when the model defines porosity_total.
    !!< Mirrors interpolate_field_galerkin_weighted so no field is ever claimed twice.
    !!< @author Meissam Bahlali
    character(len = *), intent(in) :: option_path

    logical :: interpolate

    character(len = OPTION_PATH_LEN) :: base_path
    character(len = FIELD_NAME_LEN) :: field_name
    integer :: stat

    interpolate = .false.
    if(len_trim(option_path) == 0) return
    if(have_option("/numerical_methods/disable_all_conservative_adaptivity")) return
    if(.not. have_option("/porous_media/scalar_field::Porosity")) return
    if(.not. sat_measure_is_total_porosity()) return

    base_path = trim(complete_field_path(option_path, stat = stat))

    if(.not. have_option(trim(base_path) // "/galerkin_projection/continuous")) return
    if(have_option(trim(base_path) // "/galerkin_projection/supermesh_free")) return

    if(.not. field_phase_in_first_pressure_block(option_path)) return

    field_name = field_name_from_option_path(option_path)
    if(trim(field_name) /= "PhaseVolumeFraction") return
    interpolate = saturation_family_projected()

  end function interpolate_field_galerkin_weighted_total

  logical function temperature_couples_eos()
    !!< True when any phase has a compressible density that depends on temperature and is not Boussinesq.
    !!< Mirrors massfix_temperature_couples_eos in Multiphase_TimeLoop so the projection and the nodal path agree.
    !!< @author Meissam Bahlali
    integer :: jp
    character(len = OPTION_PATH_LEN) :: base_te
    temperature_couples_eos = .false.
    do jp = 1, option_count("/material_phase")
      base_te = "/material_phase[" // int2str(jp - 1) // "]/phase_properties/Density"
      if(have_option(trim(base_te) // "/compressible") .and. &
         .not. have_option(trim(base_te) // "/compressible/Boussinesq_approximation")) then
        if(have_option(trim(base_te) // "/compressible/Linear_eos/beta") .or. &
           have_option(trim(base_te) // "/compressible/BW_eos")) then
          temperature_couples_eos = .true.
          return
        end if
      end if
      if(have_option(trim(base_te) // "/python_state") .and. &
         .not. have_option(trim(base_te) // "/python_state/Boussinesq_approximation")) then
        temperature_couples_eos = .true.
        return
      end if
    end do
  end function temperature_couples_eos

  function interpolate_field_galerkin_weighted_thermal(option_path) result(interpolate)
    !!< Selects the Temperature of the reservoir phase for projection against the bulk volumetric heat capacity.
    character(len = *), intent(in) :: option_path

    logical :: interpolate

    character(len = OPTION_PATH_LEN) :: base_path
    character(len = FIELD_NAME_LEN) :: field_name
    integer :: stat

    interpolate = .false.
    if(len_trim(option_path) == 0) return
    if(have_option("/numerical_methods/disable_all_conservative_adaptivity")) return
    if(have_option("/numerical_methods/disable_temperature_conservative_adaptivity")) return
    if(.not. have_option("/porous_media/scalar_field::Porosity")) return
    ! Compressible phases are included: the weight below carries the phase density element by element.
    ! Exception: when the density depends on temperature (Linear_eos beta, BW_eos, or a python state that is not Boussinesq), weighting temperature by rho(T) is not a heat integral and would bound a non-monotone product. Such a phase keeps the plain projection
    if(temperature_couples_eos()) return

    base_path = trim(complete_field_path(option_path, stat = stat))

    if(.not. have_option(trim(base_path) // "/galerkin_projection/continuous")) return
    if(have_option(trim(base_path) // "/galerkin_projection/supermesh_free")) return

    ! Well-block phases are excluded: their volume is the pipe, not the rock.
    if(.not. field_phase_in_first_pressure_block(option_path)) return

    field_name = field_name_from_option_path(option_path)
    interpolate = trim(field_name) == "Temperature"

  end function interpolate_field_galerkin_weighted_thermal

  function weight_supplied(weight) result(supplied)
    !!< True when an optional per-element weight was actually handed over.
    real, dimension(:), optional, intent(in) :: weight
    logical :: supplied
    supplied = .false.
    if(present(weight)) supplied = size(weight) > 0
  end function weight_supplied

  function element_mean(field, ele) result(val)
    !!< Mean of a scalar field over the nodes of one element.
    !!< Gives the element value of a P0DG field and the constant of a constant field.
    type(scalar_field), intent(in) :: field
    integer, intent(in) :: ele
    real :: val
    val = sum(ele_val(field, ele)) / real(max(ele_loc(field, ele), 1))
  end function element_mean

  subroutine capture_thermal_projection_weight(states, weight)
    !!< Bulk volumetric heat capacity per element of the current old mesh, the weight of the thermal
    !!< projection: w = phi*rho_f*cp_f + (1-phi)*rho_r*cp_r, wet rock values converted to dry ones.
    !!< Same formula as the transport equation measure, so the projection conserves the heat.
    !!< Returns a zero-length array when the thermal projection is not in use.
    type(state_type), dimension(:), intent(in) :: states
    real, dimension(:), allocatable, intent(inout) :: weight

    type(scalar_field), pointer :: porosity, density, cp_fluid, rock_den, rock_cp
    integer :: ele, stat_cp, stat_rd, stat_rc
    real :: phi, rho_f, rhocp_f, one_m_phi, rho_r, cp_r, rho_dry, cp_dry
    logical :: have_rock, cp_wet, den_wet

    if(allocated(weight)) deallocate(weight)
    allocate(weight(0))
    ! Same global conditions as interpolate_field_galerkin_weighted_thermal, so that whenever the
    ! selector claims the Temperature the weight is there.
    if(have_option("/numerical_methods/disable_all_conservative_adaptivity")) return
    if(have_option("/numerical_methods/disable_temperature_conservative_adaptivity")) return
    if(.not. has_scalar_field(states(1), "Porosity")) return
    if(.not. has_scalar_field(states(1), "Temperature")) return
    if(temperature_couples_eos()) return

    porosity => extract_scalar_field(states(1), "Porosity")
    if(.not. has_scalar_field(states(1), "Density")) then
      FLExit("The thermal projection weight needs the Density field of the first phase")
    end if
    density => extract_scalar_field(states(1), "Density")
    cp_fluid => extract_scalar_field(states(1), "TemperatureHeatCapacity", stat_cp)
    rock_den => extract_scalar_field(states(1), "porous_density", stat_rd)
    rock_cp => extract_scalar_field(states(1), "porous_heat_capacity", stat_rc)
    have_rock = (stat_rd == 0 .and. stat_rc == 0)
    if(.not. have_rock) then
      ewrite(0, *) "WARNING: thermal projection weight built from the fluid alone"
      ewrite(0, *) "         porous_density or porous_heat_capacity is missing from the state"
    end if
    cp_wet = have_option("/porous_media/porous_properties/scalar_field::porous_heat_capacity/wet_value")
    den_wet = have_option("/porous_media/porous_properties/scalar_field::porous_density/wet_value")

    deallocate(weight)
    allocate(weight(ele_count(porosity)))
    do ele = 1, ele_count(porosity)
      phi = element_mean(porosity, ele)
      ! Fluid term averaged over the element's nodes. cp_f is constant in practice, so the mean of
      ! rho_f*cp_f is mean(rho_f)*cp_f, the same value the time loop measured from PackedDensityHeatCapacity.
      rho_f = element_mean(density, ele)
      if(stat_cp == 0) then
        rhocp_f = rho_f * element_mean(cp_fluid, ele)
      else
        rhocp_f = rho_f
      end if
      weight(ele) = phi * rhocp_f
      if(have_rock) then
        one_m_phi = max(1.0 - phi, 1.0e-10)
        rho_r = element_mean(rock_den, ele)
        cp_r = element_mean(rock_cp, ele)
        rho_dry = rho_r
        if(den_wet) rho_dry = (rho_r - phi * rho_f) / one_m_phi
        cp_dry = cp_r
        if(cp_wet) then
          if(den_wet) then
            cp_dry = (rho_r * cp_r - phi * rhocp_f) / max(rho_dry * one_m_phi, 1.0e-30)
          else
            cp_dry = ((phi * rho_f + one_m_phi * rho_r) * cp_r - phi * rhocp_f) / &
              & max(rho_r * one_m_phi, 1.0e-30)
          end if
        end if
        weight(ele) = weight(ele) + one_m_phi * rho_dry * cp_dry
      end if
      weight(ele) = max(weight(ele), 1.0e-30)
    end do
    ewrite(2, *) "Captured thermal projection weight, elements: ", size(weight), &
                 " range: ", minval(weight), maxval(weight)

  end subroutine capture_thermal_projection_weight

  subroutine capture_solid_projection_weight(states, weight)
    !!< (1-phi)*rho_rock per element of the current old mesh, the weight of the solid metal projection.
    !!< phi is porosity_total where the model defines it, as in metal_reactions_exchange.
    !!< Returns a zero-length array when no metal reaction is configured.
    type(state_type), dimension(:), intent(in) :: states
    real, dimension(:), allocatable, intent(inout) :: weight

    type(scalar_field), pointer :: porosity, rock_den
    integer :: ele

    if(allocated(weight)) deallocate(weight)
    allocate(weight(0))
    ! Same global conditions as interpolate_field_galerkin_weighted_solid.
    if(have_option("/numerical_methods/disable_all_conservative_adaptivity")) return
    if(.not. has_scalar_field(states(1), "Porosity")) return
    if(.not. have_option("/porous_media/metal_reactions")) return
    if(.not. has_scalar_field(states(1), "porous_density")) then
      FLExit("The solid metal projection weight needs porous_density, which the metal reactions require anyway")
    end if

    if(has_scalar_field(states(1), "porosity_total")) then
      porosity => extract_scalar_field(states(1), "porosity_total")
    else
      porosity => extract_scalar_field(states(1), "Porosity")
    end if
    rock_den => extract_scalar_field(states(1), "porous_density")

    deallocate(weight)
    allocate(weight(ele_count(porosity)))
    do ele = 1, ele_count(porosity)
      weight(ele) = max((1.0 - element_mean(porosity, ele)) * element_mean(rock_den, ele), 1.0e-30)
    end do
    ewrite(2, *) "Captured solid projection weight, elements: ", size(weight), &
                 " range: ", minval(weight), maxval(weight)

  end subroutine capture_solid_projection_weight

  function field_is_solid_metal_tracer(field_name) result(is_solid)
    !!< True when field_name is the solid tracer of a reaction under /porous_media/metal_reactions.
    !!< Read from the options directly so this module stays independent of multi_tools.
    character(len = *), intent(in) :: field_name
    logical :: is_solid

    character(len = FIELD_NAME_LEN) :: solid_name
    integer :: i

    is_solid = .false.
    if(len_trim(field_name) == 0) return
    do i = 0, option_count("/porous_media/metal_reactions/metal_reaction") - 1
      call get_option("/porous_media/metal_reactions/metal_reaction[" // int2str(i) // "]/tracer_field_solid", solid_name)
      if(trim(solid_name) == trim(field_name)) then
        is_solid = .true.
        return
      end if
    end do

  end function field_is_solid_metal_tracer

  function interpolate_field_galerkin_weighted_solid(option_path) result(interpolate)
    !!< Selects the solid metal tracers of the reservoir block for projection against (1-phi)*rho_rock.
    !!< The weight is element-wise and exact (porosity and rock density are both P0), so the
    !!< projection conserves the solid metal mass without the nodal compromise of the scaling.
    !!< Mirrors massfix_projection_solid_tracer in Multiphase_TimeLoop so the two sides agree.
    character(len = *), intent(in) :: option_path

    logical :: interpolate

    character(len = OPTION_PATH_LEN) :: base_path
    character(len = FIELD_NAME_LEN) :: field_name
    integer :: stat

    interpolate = .false.
    if(len_trim(option_path) == 0) return
    if(have_option("/numerical_methods/disable_all_conservative_adaptivity")) return
    if(.not. have_option("/porous_media/scalar_field::Porosity")) return
    if(.not. have_option("/porous_media/metal_reactions")) return

    base_path = trim(complete_field_path(option_path, stat = stat))

    ! Only the continuous supermesh projection carries the weight.
    if(.not. have_option(trim(base_path) // "/galerkin_projection/continuous")) return
    if(have_option(trim(base_path) // "/galerkin_projection/supermesh_free")) return

    ! Well-block phases are excluded: their volume is the pipe, not the rock.
    if(.not. field_phase_in_first_pressure_block(option_path)) return

    field_name = field_name_from_option_path(option_path)
    interpolate = field_is_solid_metal_tracer(field_name)

  end function interpolate_field_galerkin_weighted_solid

  function storage_projection_active() result(active)
    !!< True when the Pressure is projected with the storage weight: one compressible reservoir phase,
    !!< or incompressible reservoir phases with rock compressibility. Not with Boussinesq.
    logical :: active
    active = .false.
    if(have_option("/numerical_methods/disable_all_conservative_adaptivity")) return
    if(have_option("/numerical_methods/disable_pressure_conservative_adaptivity")) return
    if(.not. have_option("/porous_media/scalar_field::Porosity")) return
    if(storage_fluid_part_carried()) then
      active = .true.
      return
    end if
    if(.not. have_option("/porous_media/porous_properties/scalar_field::porous_compressibility")) return
    if(.not. reservoir_phases_incompressible()) return
    active = .true.
  end function storage_projection_active

  function storage_fluid_part_carried() result(carried)
    !!< True when IC-FERST carries drho/dp across the adapt (see populate_multi_state)
    logical :: carried
    carried = have_option("/material_phase[0]/scalar_field::Fluid_storage_derivative/prescribed")
  end function storage_fluid_part_carried

  function reservoir_phases_incompressible() result(incompressible)
    !!< True when every phase of the first pressure block has an incompressible density
    logical :: incompressible

    integer :: i, nphase, npres

    incompressible = .false.
    nphase = option_count("/material_phase")
    npres = option_count("/material_phase/scalar_field::Pressure/prognostic")
    if(nphase <= 0 .or. npres <= 0) return
    do i = 0, nphase - 1
      if((i * npres) / nphase /= 0) cycle
      if(.not. have_option("/material_phase[" // int2str(i) // &
        & "]/phase_properties/Density/incompressible")) return
    end do
    incompressible = .true.
  end function reservoir_phases_incompressible

  function interpolate_field_galerkin_weighted_storage(option_path) result(interpolate)
    !!< Selects the Pressure of the reservoir block for the storage weighted projection,
    !!< which keeps the fluid held in the pores across a mesh adapt
    character(len = *), intent(in) :: option_path

    logical :: interpolate

    character(len = OPTION_PATH_LEN) :: base_path
    character(len = FIELD_NAME_LEN) :: field_name
    integer :: stat

    interpolate = .false.
    if(len_trim(option_path) == 0) return
    if(.not. storage_projection_active()) return

    base_path = trim(complete_field_path(option_path, stat = stat))

    if(.not. have_option(trim(base_path) // "/galerkin_projection/continuous")) return
    if(have_option(trim(base_path) // "/galerkin_projection/supermesh_free")) return

    ! Not the well phases
    if(.not. field_phase_in_first_pressure_block(option_path)) return

    field_name = field_name_from_option_path(option_path)
    interpolate = trim(field_name) == "Pressure"

  end function interpolate_field_galerkin_weighted_storage

  subroutine capture_storage_projection_weight(states, weight)
    !!< Storage weight of the Pressure per old element: phi*c_r for incompressible fluids,
    !!< phi*(drho/dp + c_r*rho) for one compressible phase. Zero length when not in use.
    type(state_type), dimension(:), intent(in) :: states
    real, dimension(:), allocatable, intent(inout) :: weight

    type(scalar_field), pointer :: porosity, compressibility, drhodp, density
    integer :: ele
    real :: phi, weight_max
    logical :: fluid_part, rock_part
    logical, save :: announced = .false.

    if(allocated(weight)) deallocate(weight)
    allocate(weight(0))
    if(.not. storage_projection_active()) return
    if(.not. has_scalar_field(states(1), "Porosity")) return

    fluid_part = storage_fluid_part_carried()
    rock_part = has_scalar_field(states(1), "porous_compressibility")
    if(.not. fluid_part .and. .not. rock_part) then
      FLExit("The storage projection weight needs the field porous_compressibility in the first state")
    end if

    porosity => extract_scalar_field(states(1), "Porosity")
    if(rock_part) compressibility => extract_scalar_field(states(1), "porous_compressibility")

    deallocate(weight)
    allocate(weight(ele_count(porosity)))

    if(fluid_part) then
      if(.not. has_scalar_field(states(1), "Fluid_storage_derivative")) then
        FLExit("The storage projection weight needs the field Fluid_storage_derivative of the first phase")
      end if
      if(.not. has_scalar_field(states(1), "Fluid_storage_density")) then
        FLExit("The storage projection weight needs the field Fluid_storage_density of the first phase")
      end if
      drhodp => extract_scalar_field(states(1), "Fluid_storage_derivative")
      density => extract_scalar_field(states(1), "Fluid_storage_density")
      if(ele_count(drhodp) /= ele_count(porosity) .or. ele_count(density) /= ele_count(porosity)) then
        FLExit("The storage projection weight needs its fields on meshes with the same elements")
      end if
      do ele = 1, ele_count(porosity)
        phi = element_mean(porosity, ele)
        weight(ele) = phi * max(element_mean(drhodp, ele), 0.0)
        if(rock_part) then
          weight(ele) = weight(ele) + phi * element_mean(compressibility, ele) * &
            & max(element_mean(density, ele), 0.0)
        end if
      end do
    else
      do ele = 1, ele_count(porosity)
        weight(ele) = element_mean(porosity, ele) * element_mean(compressibility, ele)
      end do
    end if

    ! Keep the weight positive. Uniform if nothing is stored.
    weight_max = 0.0
    if(size(weight) > 0) weight_max = maxval(weight)
    if(weight_max > 0.0) then
      do ele = 1, size(weight)
        weight(ele) = max(weight(ele), 1.0e-30, 1.0e-10 * weight_max)
      end do
    else
      weight = 1.0
    end if

    ewrite(2, *) "Captured storage projection weight, elements: ", size(weight), &
                 " range: ", minval(weight), maxval(weight)
    if(.not. announced) then
      if(fluid_part) then
        ewrite(1, *) "Mesh adapts carry the Pressure with the storage weight ", &
                     "(porosity x (drho/dp + rock compressibility x density))"
      else
        ewrite(1, *) "Mesh adapts carry the Pressure with the storage weight (porosity x rock compressibility)"
      end if
      announced = .true.
    end if

  end subroutine capture_storage_projection_weight

  function phase_density_projection_safe() result(safe)
    !!< True when the phase density is constant: incompressible or Boussinesq.
    !!< Mirrors massfix_phase_density_constant in Multiphase_TimeLoop.
    !!< @author Meissam Bahlali
    logical :: safe
    safe = have_option("/material_phase[0]/phase_properties/Density/incompressible") &
      & .or. have_option("/material_phase[0]/phase_properties/Density/" // &
      &                  "compressible/Boussinesq_approximation") &
      & .or. have_option("/material_phase[0]/phase_properties/Density/" // &
      &                  "python_state/Boussinesq_approximation")
  end function phase_density_projection_safe

  function sat_measure_is_total_porosity() result(is_total)
    !!< True when the saturation is conserved against the total porosity.
    !!< This is the case whenever the model defines porosity_total, matching cv-adv-dif.
    !!< @author Meissam Bahlali
    logical :: is_total
    is_total = have_option("/porous_media/porous_properties/scalar_field::porosity_total")
  end function sat_measure_is_total_porosity

  function field_phase_in_first_pressure_block(option_path) result(in_first_block)
    !!< True when the field belongs to a phase of the first (reservoir) pressure block.
    !!< The block of phase iphase, counted from zero, is (iphase * npres) / nphase + 1.
    !!< @author Meissam Bahlali
    character(len = *), intent(in) :: option_path
    logical :: in_first_block

    character(len = FIELD_NAME_LEN) :: phase_name
    integer :: i, nphase, npres

    in_first_block = .true.
    nphase = option_count("/material_phase")
    npres = option_count("/material_phase/scalar_field::Pressure/prognostic")
    if(nphase <= 0 .or. npres <= 0) return
    do i = 0, nphase - 1
      call get_option("/material_phase[" // int2str(i) // "]/name", phase_name)
      if(index(option_path, "/material_phase::" // trim(phase_name) // "/") > 0) then
        in_first_block = ((i * npres) / nphase == 0)
        return
      end if
    end do

  end function field_phase_in_first_pressure_block

  function saturation_family_projected() result(projected)
    !!< True when every reservoir PhaseVolumeFraction uses the continuous Galerkin projection.
    !!< The family is claimed all or none, so that every phase is conserved in the same measure.
    !!< Mirrors massfix_projection_saturation in Multiphase_TimeLoop.
    !!< @author Meissam Bahlali
    logical :: projected

    character(len = OPTION_PATH_LEN) :: pvf_path
    integer :: i, nphase, npres

    projected = .not. have_option("/numerical_methods/disable_all_conservative_adaptivity")
    if(.not. projected) return
    nphase = option_count("/material_phase")
    npres = option_count("/material_phase/scalar_field::Pressure/prognostic")
    if(nphase <= 0 .or. npres <= 0) then
      projected = .false.
      return
    end if
    do i = 0, nphase - 1
      if((i * npres) / nphase /= 0) cycle
      pvf_path = "/material_phase[" // int2str(i) // "]/scalar_field::PhaseVolumeFraction/prognostic"
      if(.not. have_option(trim(pvf_path))) cycle
      if(.not. have_option(trim(pvf_path) // "/galerkin_projection/continuous") &
        & .or. have_option(trim(pvf_path) // "/galerkin_projection/supermesh_free")) then
        projected = .false.
        return
      end if
    end do

  end function saturation_family_projected

  function field_name_from_option_path(option_path) result(field_name)
    !!< Recovers the field name from its option path, which reads for example
    !!< /material_phase::water/scalar_field::Concentration/prognostic
    !!< @author Meissam Bahlali
    character(len = *), intent(in) :: option_path
    character(len = FIELD_NAME_LEN) :: field_name

    integer :: i, j

    field_name = ""
    i = index(option_path, "scalar_field::")
    if(i == 0) return
    i = i + len("scalar_field::")
    if(i > len_trim(option_path)) return
    j = index(option_path(i:), "/")
    if(j == 0) then
      field_name = option_path(i:len_trim(option_path))
    else
      field_name = option_path(i:i + j - 2)
    end if

  end function field_name_from_option_path

  function field_family_is_mass_conserved(field_name) result(conserved)
    !!< Selects the fields the weighted projection conserves.
    !!< Kept on the nodal scaling instead: Temperature, solid metal tracers, and tracers of
    !!< genuinely multiphase blocks, whose conserved measures the porosity weight cannot represent.
    !!< @author Meissam Bahlali
    character(len = *), intent(in) :: field_name

    logical :: conserved
    integer :: n

    conserved = .false.
    n = len_trim(field_name)
    if(n == 0) return

    if(n > 6) then
      if(field_name(n - 5:n) == "_solid") return
    end if
    ! Solid metal tracers have their own weight, (1-phi)*rho_rock, see interpolate_field_galerkin_weighted_solid
    if(field_is_solid_metal_tracer(field_name)) return
    if(trim(field_name) == "Temperature") return

    if(trim(field_name) == "PhaseVolumeFraction") then
      ! With porosity_total the saturation belongs to the total porosity group instead.
      conserved = saturation_family_projected() .and. .not. sat_measure_is_total_porosity()
      return
    end if

    if(have_option("/numerical_methods/disable_all_conservative_adaptivity")) return

    ! The tracer measure is phi*S, which reduces to the porosity alone
    ! only when each pressure block holds a single phase.
    if(option_count("/material_phase") /= &
      & option_count("/material_phase/scalar_field::Pressure/prognostic")) return

    ! Tracers of a fully compressible phase keep the nodal scaling, which carries the density.
    if(.not. phase_density_projection_safe()) return

    conserved = trim(field_name) == "Concentration" &
      & .or. field_name(1:min(n, 13)) == "PassiveTracer" &
      & .or. field_name(1:min(n, 6)) == "Tracer" &
      & .or. field_name(1:min(n, 7)) == "Species"

  end function field_family_is_mass_conserved

  function interpolate_field_grandy_interpolation(option_path) result(interpolate)
    character(len = *), intent(in) :: option_path

    logical :: interpolate

    character(len = OPTION_PATH_LEN) :: base_path
    integer :: stat

    interpolate = .false.
    if(len_trim(option_path) == 0) return

    base_path = trim(complete_field_path(option_path, stat = stat))

    interpolate = have_option(trim(base_path) // "/grandy_interpolation")
  end function interpolate_field_grandy_interpolation

  function interpolate_field_galerkin_projection_cg_supermesh_free(option_path) result(interpolate)
    character(len = *), intent(in) :: option_path

    logical :: interpolate

    character(len = OPTION_PATH_LEN) :: base_path
    integer :: stat

    interpolate = .false.
    if(len_trim(option_path) == 0) return

    base_path = trim(complete_field_path(option_path, stat = stat))

    interpolate = have_option(trim(base_path) // "/galerkin_projection/continuous") &
      & .and. have_option(trim(base_path) // "/galerkin_projection/supermesh_free")

#ifdef DDEBUG
    if(interpolate) then
      assert(.not. have_option(trim(base_path) // "/galerkin_projection/continuous/bounded"))
    end if
#endif

  end function interpolate_field_galerkin_projection_cg_supermesh_free

  function interpolate_field_galerkin_projection_dg_supermesh_free(option_path) result(interpolate)
    character(len = *), intent(in) :: option_path

    logical :: interpolate

    character(len = OPTION_PATH_LEN) :: base_path
    integer :: stat

    interpolate = .false.
    if(len_trim(option_path) == 0) return

    base_path = trim(complete_field_path(option_path, stat = stat))

    interpolate = have_option(trim(base_path) // "/galerkin_projection/discontinuous") &
      & .and. have_option(trim(base_path) // "/galerkin_projection/supermesh_free")

  end function interpolate_field_galerkin_projection_dg_supermesh_free

  subroutine collect_fields_to_interpolate_single_state(test, input_state_new, input_state_old, output_state_new, output_state_old)
    interface
      function test(option_path)
        implicit none
        character(len = *), intent(in) :: option_path
        logical :: test
      end function test
    end interface
    type(state_type), intent(inout) :: input_state_new
    type(state_type), intent(inout) :: input_state_old
    type(state_type), intent(inout) :: output_state_new
    type(state_type), intent(inout) :: output_state_old

    type(state_type), dimension(1) :: input_states_new
    type(state_type), dimension(1) :: input_states_old
    type(state_type), dimension(1) :: output_states_new
    type(state_type), dimension(1) :: output_states_old

    input_states_new = (/input_state_new/)
    input_states_old = (/input_state_old/)
    output_states_new = (/output_state_new/)
    output_states_old = (/output_state_old/)

    call collect_fields_to_interpolate(test, input_states_new, input_states_old, output_states_new, output_states_old)

    input_state_new = input_states_new(1)
    input_state_old = input_states_old(1)
    output_state_new = output_states_new(1)
    output_state_old = output_states_old(1)

  end subroutine collect_fields_to_interpolate_single_state

  subroutine collect_fields_to_interpolate_multiple_states(test, input_states_new, input_states_old, output_states_new, output_states_old)
    !!< Collect all fields in the supplied input_old and input_new states that
    !!< pass the supplied tests, and insert them into output_state_new and
    !!< output_state_old

    interface
      function test(option_path)
        implicit none
        character(len = *), intent(in) :: option_path
        logical :: test
      end function test
    end interface
    type(state_type), dimension(:), intent(in) :: input_states_new
    type(state_type), dimension(:), intent(in) :: input_states_old
    type(state_type), dimension(:), intent(inout) :: output_states_new
    type(state_type), dimension(:), intent(inout) :: output_states_old

    integer :: i, j
    type(scalar_field), pointer :: s_field_new, s_field_old
    type(tensor_field), pointer :: t_field_new, t_field_old
    type(vector_field), pointer :: v_field_new , v_field_old

#ifdef DDEBUG
    assert(size(input_states_new)==size(input_states_old))
    assert(size(output_states_new)==size(output_states_old))
    assert(size(input_states_new)==size(output_states_new))
#endif

    do j = 1, size(input_states_new)

      assert(scalar_field_count(input_states_new(j)) == scalar_field_count(input_states_old(j)))

      do i = 1, scalar_field_count(input_states_new(j))
        s_field_new => extract_scalar_field(input_states_new(j), i)
        s_field_old => extract_scalar_field(input_states_old(j), i)
#ifdef DDEBUG
        assert(trim(s_field_new%name) == trim(s_field_old%name))
        assert(trim(s_field_new%option_path) == trim(s_field_old%option_path))
#endif
        if(.not.aliased(s_field_new).and.test(s_field_new%option_path)) then
          ewrite(2, *) "    Found ", trim(s_field_new%name)
          ! make sure we keep the multi-material_phase/state safe names from state
          call insert(output_states_new(j), s_field_new, trim(input_states_new(j)%scalar_names(i)))
          call insert(output_states_old(j), s_field_old, trim(input_states_old(j)%scalar_names(i)))
        end if
      end do

      assert(vector_field_count(input_states_new(j)) == vector_field_count(input_states_old(j)))

      do i = 1, vector_field_count(input_states_new(j))
        v_field_new => extract_vector_field(input_states_new(j), i)
        v_field_old => extract_vector_field(input_states_old(j), i)
#ifdef DDEBUG
        assert(trim(v_field_new%name) == trim(v_field_old%name))
        assert(trim(v_field_new%option_path) == trim(v_field_old%option_path))
#endif
        if(index(trim(v_field_new%name), "Coordinate") /= 0) cycle
        if(.not.aliased(v_field_new).and.test(v_field_new%option_path)) then
          ewrite(2, *) "    Found ", trim(v_field_new%name)
          ! make sure we keep the multi-material_phase/state safe names from state
          call insert(output_states_new(j), v_field_new, trim(input_states_new(j)%vector_names(i)))
          call insert(output_states_old(j), v_field_old, trim(input_states_old(j)%vector_names(i)))
        end if
      end do

      assert(tensor_field_count(input_states_new(j)) == tensor_field_count(input_states_old(j)))

      do i = 1, tensor_field_count(input_states_new(j))
        t_field_new => extract_tensor_field(input_states_new(j), i)
        t_field_old => extract_tensor_field(input_states_old(j), i)
#ifdef DDEBUG
        assert(trim(t_field_new%name) == trim(t_field_old%name))
        assert(trim(t_field_new%option_path) == trim(t_field_old%option_path))
#endif
        if(.not.aliased(t_field_new).and.test(t_field_new%option_path)) then
          ewrite(2, *) "    Found ", trim(t_field_new%name)
          ! make sure we keep the multi-material_phase/state safe names from state
          call insert(output_states_new(j), t_field_new, trim(input_states_new(j)%tensor_names(i)))
          call insert(output_states_old(j), t_field_old, trim(input_states_old(j)%tensor_names(i)))
        end if
      end do
    end do

  end subroutine collect_fields_to_interpolate_multiple_states

  subroutine interpolation_manager_check_options()
    !!< Check interpolation algorithm selection options

    character(len = OPTION_PATH_LEN) :: base_path
    integer :: i, j

    ewrite(2, *) "Checking interpolation algorithm selection options"

    do i = 0, option_count("/material_phase") - 1
      do j = 0, option_count("/material_phase[" // int2str(i) // "]/scalar_field") - 1
        base_path = complete_field_path("/material_phase[" // int2str(i) // "]/scalar_field[" // int2str(j) // "]")
        if(have_option(trim(base_path) // "/galerkin_projection/supermesh_free")) then
          FLExit("Supermesh free Galerkin projection is not yet available")
        end if
      end do
      do j = 0, option_count("/material_phase[" // int2str(i) // "]/vector_field") - 1
        base_path = complete_field_path("/material_phase[" // int2str(i) // "]/vector_field[" // int2str(j) // "]")
        if(have_option(trim(base_path) // "/galerkin_projection/supermesh_free")) then
          FLExit("Supermesh free Galerkin projection is not yet available")
        end if
      end do
      do j = 0, option_count("/material_phase[" // int2str(i) // "]/tensor_field") - 1
        base_path = complete_field_path("/material_phase[" // int2str(i) // "]/tensor_field[" // int2str(j) // "]")
        if(have_option(trim(base_path) // "/galerkin_projection/supermesh_free")) then
          FLExit("Supermesh free Galerkin projection is not yet available")
        end if
      end do
    end do

    ewrite(2, *) "Finished checking interpolation algorithm selection options"

  end subroutine interpolation_manager_check_options

  subroutine prepare_periodic_states_for_interpolation(mesh_old, mesh_new)
    type(state_type), intent(inout) :: mesh_old, mesh_new

    type(vector_field), pointer :: positions_new
    type(mesh_type), pointer :: new_mesh
    type(mesh_type) :: new_mesh_unperiodic

    type(vector_field) :: expanded_positions
    type(vector_field), pointer :: positions_old
    type(mesh_type), pointer :: old_mesh
    type(mesh_type) :: old_mesh_unperiodic, old_mesh_expanded

    integer :: field
    type(scalar_field), pointer :: p_field_s, u_field_s
    type(scalar_field) :: field_s
    type(vector_field), pointer :: p_field_v, u_field_v
    type(vector_field) :: field_v
    type(tensor_field), pointer :: p_field_t, u_field_t
    type(tensor_field) :: field_t

    type(element_type), pointer :: x_shape, mesh_shape

    integer :: j, node, total_multiple

    type(state_type) :: unwrapped_state

    integer :: dim

    ! Easiest first. Unwrap the coordinate of mesh_new, reallocate all the fields,
    ! and remap periodic -> nonperiodic.

    positions_new => extract_vector_field(mesh_new, "Coordinate")
    new_mesh => extract_mesh(mesh_new, "Mesh")
    dim = positions_new%dim

    x_shape => positions_new%mesh%shape
    mesh_shape => new_mesh%shape
    if (mesh_shape%degree/=x_shape%degree .or. &
      continuity(new_mesh)/=0) then
      ! make a non-periodic version of the mesh
      new_mesh_unperiodic = make_mesh(positions_new%mesh, mesh_shape, &
        continuity=continuity(new_mesh), name=trim(new_mesh%name)//"Unperiodic")
    else
      new_mesh_unperiodic = positions_new%mesh
      call incref(new_mesh_unperiodic)
    end if

    do field=1,scalar_field_count(mesh_new)
      p_field_s => extract_scalar_field(mesh_new, field)
      call allocate(field_s, new_mesh_unperiodic, trim(p_field_s%name))
      field_s%option_path = p_field_s%option_path
      call remap_field(p_field_s, field_s)
      call insert(mesh_new, field_s, trim(mesh_new%scalar_names(field)))
      call deallocate(field_s)
    end do

    do field=1,vector_field_count(mesh_new)
      p_field_v => extract_vector_field(mesh_new, field)
      if (trim(p_field_v%name) == "Coordinate") then
        cycle
      end if
      call allocate(field_v, p_field_v%dim, new_mesh_unperiodic, trim(p_field_v%name))
      field_v%option_path = p_field_v%option_path
      call remap_field(p_field_v, field_v)
      call insert(mesh_new, field_v, trim(mesh_new%vector_names(field)))
      call deallocate(field_v)
    end do

    do field=1,tensor_field_count(mesh_new)
      p_field_t => extract_tensor_field(mesh_new, field)
      call allocate(field_t, new_mesh_unperiodic, trim(p_field_t%name))
      field_t%option_path = p_field_t%option_path
      call remap_field(p_field_t, field_t)
      call insert(mesh_new, field_t, trim(mesh_new%tensor_names(field)))
      call deallocate(field_t)
    end do

    ! replace mesh with non-periodic version:
    call insert(mesh_new, new_mesh_unperiodic, "Mesh")
    call deallocate(new_mesh_unperiodic)

    ! OK. Let's do the same for the old fields, with the additional twist
    ! that we duplicate the mesh on either side of the periodic boundary.
    ! Since the boundaries of the new domain don't match up with the old one,
    ! this is necessary so the new domain can find the relevant information.

    positions_old => extract_vector_field(mesh_old, "Coordinate")
    old_mesh => extract_mesh(mesh_old, "Mesh")
    dim = positions_old%dim

    x_shape => positions_old%mesh%shape
    mesh_shape => old_mesh%shape
    if (mesh_shape%degree/=x_shape%degree .or. &
      continuity(old_mesh)/=0) then
      ! make a non-periodic version of the mesh
      old_mesh_unperiodic = make_mesh(positions_old%mesh, mesh_shape, &
        continuity=continuity(old_mesh), name=trim(old_mesh%name)//"Unperiodic")
    else
      old_mesh_unperiodic = positions_old%mesh
      call incref(old_mesh_unperiodic)
    end if

    call expand_periodic_mesh(positions_old, old_mesh_unperiodic, &
      expanded_positions, old_mesh_expanded)

    total_multiple = element_count(old_mesh_expanded)/element_count(old_mesh_unperiodic)
    assert(element_count(old_mesh_expanded) == total_multiple*element_count(old_mesh_unperiodic))

    ! Let's unwrap everything and put it into the unwrapped_state.
    do field=1,scalar_field_count(mesh_old)
      p_field_s => extract_scalar_field(mesh_old, field)
      call allocate(field_s, old_mesh_unperiodic, trim(p_field_s%name))
      call remap_field(p_field_s, field_s)
      call insert(unwrapped_state, field_s, trim(p_field_s%name))
      call deallocate(field_s)
    end do

    do field=1,vector_field_count(mesh_old)
      p_field_v => extract_vector_field(mesh_old, field)
      call allocate(field_v, p_field_v%dim, old_mesh_unperiodic, trim(p_field_v%name))
      call remap_field(p_field_v, field_v)
      call insert(unwrapped_state, field_v, trim(p_field_v%name))
      call deallocate(field_v)
    end do

    do field=1,tensor_field_count(mesh_old)
      p_field_t => extract_tensor_field(mesh_old, field)
      call allocate(field_t, old_mesh_unperiodic, trim(p_field_t%name))
      call remap_field(p_field_t, field_t)
      call insert(unwrapped_state, field_t, trim(p_field_t%name))
      call deallocate(field_t)
    end do

    ! now copy the unwrapped fields into expanded versions, and put them
    ! in mesh_old states

    do field=1,scalar_field_count(mesh_old)
      p_field_s => extract_scalar_field(mesh_old, field)
      u_field_s => extract_scalar_field(unwrapped_state, trim(p_field_s%name))
      call allocate(field_s, old_mesh_expanded, trim(p_field_s%name))
      field_s%option_path = p_field_s%option_path
      do node=1,node_count(u_field_s)
        do j=0,total_multiple-1
          call set(field_s, node + j*node_count(u_field_s), node_val(u_field_s, node))
        end do
      end do
      call insert(mesh_old, field_s, trim(mesh_old%scalar_names(field)))
      call deallocate(field_s)
    end do

    do field=1,vector_field_count(mesh_old)
      p_field_v => extract_vector_field(mesh_old, field)
      if (trim(p_field_v%name) == "Coordinate") then
        cycle
      end if
      u_field_v => extract_vector_field(unwrapped_state, trim(p_field_v%name))
      call allocate(field_v, p_field_v%dim, old_mesh_expanded, trim(p_field_v%name))
      field_v%option_path = p_field_v%option_path
      do node=1,node_count(u_field_v)
        do j=0,total_multiple-1
          call set(field_v, node + j*node_count(u_field_v), node_val(u_field_v, node))
        end do
      end do
      call insert(mesh_old, field_v, trim(mesh_old%vector_names(field)))
      call deallocate(field_v)
    end do

    do field=1,tensor_field_count(mesh_old)
      p_field_t => extract_tensor_field(mesh_old, field)
      u_field_t => extract_tensor_field(unwrapped_state, trim(p_field_t%name))
      call allocate(field_t, old_mesh_expanded, trim(p_field_t%name))
      field_t%option_path = p_field_t%option_path
      do node=1,node_count(u_field_t)
        do j=0,total_multiple-1
          call set(field_t, node + j*node_count(u_field_t), node_val(u_field_t, node))
        end do
      end do
      call insert(mesh_old, field_t, trim(mesh_old%tensor_names(field)))
      call deallocate(field_t)
    end do

    ! replace mesh and positions with expanded non-periodic version:
    call insert(mesh_old, old_mesh_expanded, "Mesh")
    call insert(mesh_old, expanded_positions, "Coordinate")

    ! debugging vtus:
    !call insert(unwrapped_state, old_mesh_unperiodic, "Mesh")
    !call vtk_write_state("unwrapped", 0, model="Mesh", state=(/unwrapped_state/))
    !call vtk_write_state("mesh_new", 0, model="Mesh", state=(/mesh_new/))
    !call vtk_write_state("mesh_old", 0, model="Mesh", state=(/mesh_old/))

    call deallocate(old_mesh_unperiodic)
    call deallocate(old_mesh_expanded)
    call deallocate(expanded_positions)
    call deallocate(unwrapped_state)

  end subroutine prepare_periodic_states_for_interpolation

  subroutine expand_periodic_mesh(positions_in, mesh_in, &
    expanded_positions, expanded_mesh)
    ! creates an expanded version of the provided positions_in field
    ! and the (possibly different) mesh_in, adding periodic copies
    ! by applying the periodic (inverse) maps
    type(vector_field), intent(in):: positions_in
    type(mesh_type), intent(in):: mesh_in
    type(vector_field), intent(out):: expanded_positions
    type(mesh_type), intent(out):: expanded_mesh

    type(vector_field) :: positions
    type(mesh_type) :: mesh, expanded_x_mesh
    character(len=OPTION_PATH_LEN) :: periodic_mapping_python, inverse_periodic_mapping_python
    real, dimension(:, :), allocatable :: forward_mapped_nodes, inverse_mapped_nodes
    integer :: multiple, j, bc, no_bcs, ele, node, total_multiple
    integer :: dim

    dim = positions_in%dim

    no_bcs = option_count(trim(periodic_boundary_option_path(dim)) // '/from_mesh/periodic_boundary_conditions')
    total_multiple = 1

    positions = positions_in
    mesh = mesh_in
    call incref(positions)
    call incref(mesh)

    do bc=0,no_bcs-1

      ! figure out how many copies to make
      multiple = 2 ! for the current mesh, as well as the one under the forward periodic mapping
      if (have_option(trim(periodic_boundary_option_path(dim)) // '/from_mesh/periodic_boundary_conditions['//int2str(bc)//']/inverse_coordinate_map')) then
        multiple = multiple + 1 ! plus the inverse periodic mapping, if we have it
      end if
      total_multiple = total_multiple * multiple

      ! expand the coordinate mesh
      call allocate(expanded_x_mesh, multiple * node_count(positions), multiple * ele_count(positions), &
                 &  positions%mesh%shape, positions%mesh%name)
      do ele=1,ele_count(positions)
        do j=0,multiple-1
          call set_ele_nodes(expanded_x_mesh, ele + j*ele_count(positions), ele_nodes(positions, ele) + j*node_count(positions))
        end do
      end do

      ! do the same for the provided 'mesh_in'
      if (positions_in%mesh==mesh_in) then
        expanded_mesh = expanded_x_mesh
        call incref(expanded_mesh)
      else
        call allocate(expanded_mesh, multiple * node_count(mesh), multiple * ele_count(mesh), &
                 &  mesh%shape, mesh%name)
        expanded_mesh%continuity=mesh%continuity
        do ele=1,ele_count(mesh)
          do j=0,multiple-1
            call set_ele_nodes(expanded_mesh, ele + j*ele_count(mesh), ele_nodes(mesh, ele) + j*node_count(mesh))
          end do
        end do
      end if

      call allocate(expanded_positions, dim, expanded_x_mesh, positions%name)
      call deallocate(expanded_x_mesh)

      do node=1, node_count(positions)
        call set(expanded_positions, node, node_val(positions, node))
      end do

      call get_option(trim(periodic_boundary_option_path(dim)) // '/from_mesh/periodic_boundary_conditions['//int2str(bc)//']/coordinate_map', periodic_mapping_python)
      allocate(forward_mapped_nodes(dim, node_count(positions)))
      call set_from_python_function(forward_mapped_nodes, periodic_mapping_python, positions, time=0.0)
      do node=1, node_count(positions)
        call set(expanded_positions, node + node_count(positions), forward_mapped_nodes(:, node))
      end do
      deallocate(forward_mapped_nodes)

      if (have_option(trim(periodic_boundary_option_path(dim)) // '/from_mesh/periodic_boundary_conditions['//int2str(bc)//']/inverse_coordinate_map')) then
        call get_option(trim(periodic_boundary_option_path(dim)) // '/from_mesh/periodic_boundary_conditions['//int2str(bc)//']/inverse_coordinate_map', inverse_periodic_mapping_python)
        allocate(inverse_mapped_nodes(dim, node_count(positions)))
        call set_from_python_function(inverse_mapped_nodes, inverse_periodic_mapping_python, positions, time=0.0)
        do node=1,node_count(positions)
          call set(expanded_positions, node + 2*node_count(positions), inverse_mapped_nodes(:, node))
        end do
        deallocate(inverse_mapped_nodes)
      end if

      call deallocate(mesh)
      call deallocate(positions)
      positions = expanded_positions
      mesh = expanded_mesh
    end do

  end subroutine expand_periodic_mesh

end module interpolation_manager
