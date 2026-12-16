! -----------------------------------------------------------------------------
! This file is part of Fortran-YAML: a lightweight YAML parser written in
! object-oriented Fortran.
!
! Official repository: https://github.com/BoldingBruggeman/fortran-yaml
! -----------------------------------------------------------------------------

program test_yaml

   use yaml_types
   use yaml
   use, intrinsic :: iso_fortran_env

   character(error_length) :: error
   character(256) :: path
   class (type_node),pointer :: root

   call get_command_argument(1, path)
   if (path=='') then
      write (*,*) 'ERROR: path to YAML file not provided.'
      stop 2
   end if
   root => parse(path,unit=100,error=error)
   if (error/='') then
      write (*,*) 'PARSE ERROR: '//trim(error)
      stop 1
   end if
   call root%dump(unit=output_unit,indent=0)
   call root%finalize()
   deallocate(root)

end program

!------------------------------------------------------------------------------
! SPDX-FileCopyrightText: 2013-2026 Bolding & Bruggeman ApS
! SPDX-FileCopyrightText: 2027 Bruggeman Marine Models Ltd
! SPDX-License-Identifier: EUPL-1.2
!------------------------------------------------------------------------------
