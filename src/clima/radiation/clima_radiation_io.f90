! Read the native HDF5 arrays directly into the layout used in a band solve.
! All file access, spectral binning and grid comparisons happen at setup.
module clima_radiation_io
  use ieee_arithmetic, only: ieee_is_finite
  use h5fortran, only: hdf5_file, is_hdf5, H5T_FLOAT_F, HSIZE_T
  use futils, only: is_close, interp_discrete_to_bins, inter2
  use clima_const, only: dp, c_light, s_str_len, log10tiny
  use clima_types, only: ClimaSettings, SettingsOpacity
  use clima_radiation_mixing, only: init_mixing
  use clima_radiation_tables, only: RadiationModel, RTChannel, IRChannel, SolarChannel, LineTable, ParticleTable, &
                                    Interval, valid_axis, locate, add_knots
  implicit none
  private
  public :: read_opacities, read_stellar_flux

  type :: TableFile
    type(hdf5_file) :: h
  contains
    final :: close_file
  end type

  type :: Continuum
    real(dp), allocatable :: temperature(:), logxs(:,:)
  end type

  character, parameter :: nl = new_line(' ')

contains

  subroutine open_file(file, path, err)
    type(TableFile), intent(out) :: file
    character(*), intent(in) :: path
    character(:), allocatable, intent(out) :: err
    if (.not.is_hdf5(path)) then
      err = 'Failed to read "'//path//'".'
      return
    endif
    call file%h%open(path,'r')
  end subroutine

  subroutine close_file(file)
    type(TableFile), intent(inout) :: file
    if (file%h%is_open) call file%h%close()
  end subroutine

  subroutine dimensions(file, name, ndim, dims, err)
    type(TableFile), intent(in) :: file
    character(*), intent(in) :: name
    integer, intent(in) :: ndim
    integer(HSIZE_T), allocatable, intent(out) :: dims(:)
    character(:), allocatable, intent(out) :: err
    associate(h => file%h)
      if (.not.h%exists(name)) then
        err = h%filename//': missing dataset '//name
      else if (h%ndims(name) /= ndim .or. h%class(name) /= H5T_FLOAT_F) then
        err = h%filename//': invalid rank or type for '//name
      else
        call h%shape(name,dims)
        if (any(dims < 1)) err = h%filename//': empty dataset '//name
      endif
    end associate
  end subroutine

  subroutine vector(file, name, values, err)
    type(TableFile), intent(in) :: file
    character(*), intent(in) :: name
    real(dp), allocatable, intent(out) :: values(:)
    character(:), allocatable, intent(out) :: err
    integer(HSIZE_T), allocatable :: dims(:)
    call dimensions(file,name,1,dims,err)
    if (allocated(err)) return
    allocate(values(dims(1)))
    call file%h%read(name,values)
    if (any(.not.ieee_is_finite(values))) err = file%h%filename//': nonfinite '//name
  end subroutine

  subroutine read_axis(file, name, values, err)
    type(TableFile), intent(in) :: file
    character(*), intent(in) :: name
    real(dp), allocatable, intent(out) :: values(:)
    character(:), allocatable, intent(out) :: err
    call vector(file,name,values,err)
    if (allocated(err)) return
    if (.not.valid_axis(values)) err = file%h%filename//': expected increasing '//name
  end subroutine

  subroutine matrix(file, name, rows, cols, values, err)
    type(TableFile), intent(in) :: file
    character(*), intent(in) :: name
    integer, intent(in) :: rows, cols
    real(dp), allocatable, intent(out) :: values(:,:)
    character(:), allocatable, intent(out) :: err
    integer(HSIZE_T), allocatable :: dims(:)
    call dimensions(file,name,2,dims,err)
    if (allocated(err)) return
    if (any(dims /= [rows,cols])) then
      err = file%h%filename//': incompatible shape for '//name
      return
    endif
    allocate(values(rows,cols))
    call file%h%read(name,values)
    if (any(.not.ieee_is_finite(values))) err = file%h%filename//': nonfinite '//name
  end subroutine

  ! Stellar and continuum files use a short linear transition to their
  ! out-of-range values. Preserve the original fractional width (1e-4).
  subroutine bin_spectrum(edges, x, y, fill, values, err)
    real(dp), intent(in) :: edges(:), x(:), y(:), fill
    real(dp), intent(out) :: values(:)
    character(:), allocatable, intent(out) :: err
    integer :: n, status
    real(dp), parameter :: width = 1.e-4_dp
    n = size(x)
    call inter2(size(edges),edges,values,n+4,[0._dp,x(1)*(1-width),x,x(n)*(1+width),huge(width)], &
                [fill,fill,y,fill,fill],status)
    if (status /= 0) err = 'Could not bin spectrum'
  end subroutine

  subroutine read_stellar_flux(path, edges, flux, err)
    character(*), intent(in) :: path
    real(dp), intent(in) :: edges(:)
    real(dp), intent(out) :: flux(:)
    character(:), allocatable, intent(out) :: err
    real(dp), allocatable :: x(:), y(:)
    real(dp) :: wavelength, value
    integer :: io, unit, n, i
    open(newunit=unit,file=path,status='old',action='read',iostat=io)
    if (io /= 0) then
      err = 'Could not open stellar spectrum '//path
      return
    endif
    n = 0
    read(unit,*,iostat=io)
    do while (io == 0)
      read(unit,*,iostat=io) wavelength, value
      if (io == 0) n = n+1
    enddo
    if (.not.is_iostat_end(io) .or. n < 2) then
      close(unit)
      err = 'Expected a header followed by wavelength and flux in '//path
      return
    endif
    allocate(x(n),y(n))
    rewind(unit)
    read(unit,*)
    do i = 1,n
      read(unit,*,iostat=io) x(i), y(i)
      if (io /= 0) exit
    enddo
    close(unit)
    if (io /= 0 .or. .not.valid_axis(x) .or. x(1) <= 0 .or. any(.not.ieee_is_finite(y))) then
      err = 'Invalid stellar spectrum in '//path
      return
    endif
    call bin_spectrum(edges,x,y,0._dp,flux,err)
    if (allocated(err)) return
    ! mW/m^2/nm to mW/m^2/Hz at the mean wavelength of each bin.
    do i = 1,size(flux)
      wavelength = 0.5_dp*(edges(i)+edges(i+1))
      flux(i) = flux(i)*(((wavelength*1.e-9_dp)*wavelength)/c_light)
    enddo
  end subroutine

  subroutine read_channel(file, kind, edges, channel, err)
    type(TableFile), intent(in) :: file
    integer, intent(in) :: kind
    real(dp), intent(in) :: edges(:)
    type(RTChannel), intent(out) :: channel
    character(:), allocatable, intent(out) :: err
    integer :: lo, hi
    channel%channel_type = kind
    if (kind == IRChannel) then
      call read_axis(file,'ir_wavl',channel%wavl,err)
    else
      call read_axis(file,'sol_wavl',channel%wavl,err)
    endif
    if (allocated(err)) return
    channel%wavl = channel%wavl*1.e3_dp
    lo = minloc(abs(edges-channel%wavl(1)),dim=1)
    hi = lo+size(channel%wavl)-1
    if (hi <= size(edges)) then
      if (all(is_close(channel%wavl,edges(lo:hi),tol=1.e-7_dp))) then
        channel%ind_start = lo
        channel%ind_end = hi-1
        channel%nw = hi-lo
        channel%freq = c_light/(channel%wavl*1.e-9_dp)
        return
      endif
    endif
    err = file%h%filename//': channel edges must match consecutive k-distribution bins'
  end subroutine

  subroutine read_line(path, table, edges, weights, err)
    character(*), intent(in) :: path
    type(LineTable), intent(inout) :: table
    real(dp), allocatable, intent(inout) :: edges(:), weights(:)
    character(:), allocatable, intent(out) :: err
    type(TableFile) :: file
    real(dp), allocatable :: wavl(:), w(:)
    integer(HSIZE_T), allocatable :: dims(:)
    call open_file(file,path,err)
    if (allocated(err)) return
    call vector(file,'weights',w,err)
    if (allocated(err)) return
    call read_axis(file,'log10P',table%logp,err)
    if (allocated(err)) return
    call read_axis(file,'T',table%temperature,err)
    if (allocated(err)) return
    call read_axis(file,'wavelengths',wavl,err)
    if (allocated(err)) return
    wavl = wavl*1.e3_dp
    if (.not.allocated(edges)) then
      edges = wavl
      weights = w
    endif
    if (size(w) /= size(weights) .or. size(wavl) /= size(edges) .or. wavl(1) <= 0) then
      err = path//': incompatible quadrature or wavelengths'
      return
    endif
    if (.not.all(is_close(w,weights,tol=1.e-12_dp)) .or. .not.all(is_close(wavl,edges,tol=1.e-7_dp))) then
      err = path//': mismatched k weights or wavelength edges'
      return
    endif
    call dimensions(file,'log10k',4,dims,err)
    if (allocated(err)) return
    if (any(dims /= [size(w),size(table%logp),size(table%temperature),size(edges)-1])) then
      err = path//': expected log10k(k,pressure,temperature,band)'
      return
    endif
    allocate(table%logk(dims(1),dims(2),dims(3),dims(4)))
    call file%h%read('log10k',table%logk)
    if (any(.not.ieee_is_finite(table%logk))) err = path//': nonfinite log10k'
  end subroutine

  ! Share interpolation brackets for matching axes. A shorter temperature
  ! prefix (e.g. ozone) clamps to its last knot in line_depth.
  subroutine group_grids(lines)
    type(LineTable), intent(inout) :: lines(:)
    integer :: i, j, n, longest
    do i = 1,size(lines)
      lines(i)%grid = i
      n = size(lines(i)%temperature)
      longest = n
      do j = 1,size(lines)
        if (size(lines(j)%temperature) < longest) cycle
        if (size(lines(j)%logp) /= size(lines(i)%logp)) cycle
        if (all(lines(j)%logp == lines(i)%logp) .and. all(lines(j)%temperature(:n) == lines(i)%temperature)) then
          lines(i)%grid = j
          longest = size(lines(j)%temperature)
        endif
      enddo
    enddo
  end subroutine

  subroutine read_continuum(path, name, edges, table, err)
    character(*), intent(in) :: path, name
    real(dp), intent(in) :: edges(:)
    type(Continuum), intent(out) :: table
    character(:), allocatable, intent(out) :: err
    type(TableFile) :: file
    real(dp), allocatable :: wavl(:), values(:,:), xs(:)
    integer :: i
    call open_file(file,path,err)
    if (allocated(err)) return
    call read_axis(file,'wavelengths',wavl,err)
    if (allocated(err)) return
    wavl = wavl*1.e3_dp
    if (.not.file%h%exists(name)) then
      err = path//': missing dataset '//name
      return
    endif
    if (file%h%ndims(name) == 1) then
      call vector(file,name,xs,err)
      if (allocated(err)) return
      if (size(xs) /= size(wavl)) then
        err = path//': inconsistent wavelengths and cross sections'
        return
      endif
      allocate(table%temperature(0))
      values = reshape(xs,[1,size(xs)])
    else
      call read_axis(file,'T',table%temperature,err)
      if (allocated(err)) return
      call matrix(file,name,size(table%temperature),size(wavl),values,err)
      if (allocated(err)) return
    endif
    allocate(table%logxs(size(values,1),size(edges)-1))
    do i = 1,size(values,1)
      call bin_spectrum(edges,wavl,values(i,:),log10tiny,table%logxs(i,:),err)
      if (allocated(err)) return
    enddo
  end subroutine

  ! Interpolate log cross sections on the union of the original knots.
  ! Every original segment remains linear, including the constant tails.
  subroutine pack_continuum(tables, model)
    type(Continuum), intent(in) :: tables(:)
    type(RadiationModel), intent(inout) :: model
    real(dp), allocatable :: knots(:)
    integer :: i, j, k, n
    type(Interval) :: pos
    n = 0
    do i = 1,size(tables)
      n = n+size(tables(i)%temperature)
    enddo
    allocate(knots(max(n,2)))
    n = 0
    do i = 1,size(tables)
      call add_knots(tables(i)%temperature,knots,n)
    enddo
    if (n == 0) then
      knots(:2) = [0._dp,1._dp]
      n = 2
    endif
    model%temperature = knots(:n)
    allocate(model%absorption(size(tables),n,model%nbands))
    do i = 1,size(tables)
      associate(t => tables(i))
        do j = 1,n
          if (size(t%temperature) == 0) then
            model%absorption(i,j,:) = t%logxs(1,:)
          else
            pos = locate(t%temperature,knots(j))
            k = pos%lo
            model%absorption(i,j,:) = (1-pos%fraction)*t%logxs(k,:) + pos%fraction*t%logxs(k+1,:)
          endif
        enddo
      end associate
    enddo
  end subroutine

  subroutine read_photo(path, edges, photo, err)
    character(*), intent(in) :: path
    real(dp), intent(in) :: edges(:)
    real(dp), intent(out) :: photo(:)
    character(:), allocatable, intent(out) :: err
    type(TableFile) :: file
    real(dp), allocatable :: wavl(:), xs(:)
    call open_file(file,path,err)
    if (allocated(err)) return
    call read_axis(file,'wavelengths',wavl,err)
    if (allocated(err)) return
    call vector(file,'photoabsorption',xs,err)
    if (allocated(err)) return
    if (size(xs) /= size(wavl)) then
      err = path//': inconsistent wavelengths and cross sections'
      return
    endif
    call interp_discrete_to_bins(edges,wavl,log10(max(xs,tiny(1._dp))),photo,'FillValue',log10tiny,err)
    if (allocated(err)) return
    photo = 10._dp**photo
  end subroutine

  subroutine read_particle(path, edges, table, err)
    character(*), intent(in) :: path
    real(dp), intent(in) :: edges(:)
    type(ParticleTable), intent(inout) :: table
    character(:), allocatable, intent(out) :: err
    type(TableFile) :: file
    character(4), parameter :: fields(3) = ['qext','w0  ','g0  ']
    real(dp), allocatable :: wavl(:), values(:,:)
    integer :: k, i, n
    call open_file(file,path,err)
    if (allocated(err)) return
    call read_axis(file,'wavelengths',wavl,err)
    if (allocated(err)) return
    call read_axis(file,'radii',table%radius,err)
    if (allocated(err)) return
    table%radius = table%radius/1.e4_dp ! microns to cm
    n = size(table%radius)
    allocate(table%values(3,n,size(edges)-1))
    do k = 1,3
      call matrix(file,trim(fields(k)),n,size(wavl),values,err)
      if (allocated(err)) return
      do i = 1,n
        call interp_discrete_to_bins(edges,wavl,values(i,:),table%values(k,i,:),'Constant',err=err)
        if (allocated(err)) return
      enddo
    enddo
  end subroutine

  logical function enabled(flag)
    logical, allocatable, intent(in) :: flag
    enabled = .false.
    if (allocated(flag)) enabled = flag
  end function

  ! Resolve automatic selections in species order. Explicit lists retain
  ! their supplied order, which matters for pairwise resort and rebin.
  subroutine select_files(folder, gases, automatic, requested, names)
    character(*), intent(in) :: folder, gases(:)
    logical, allocatable, intent(in) :: automatic
    character(s_str_len), allocatable, intent(in) :: requested(:)
    character(s_str_len), allocatable, intent(out) :: names(:)
    integer :: i
    logical :: found(size(gases))
    if (enabled(automatic)) then
      do i = 1,size(gases)
        inquire(file=folder//trim(gases(i))//'.h5',exist=found(i))
      enddo
      names = pack(gases,found)
    else if (allocated(requested)) then
      names = requested
    else
      allocate(names(0))
    endif
  end subroutine

  subroutine describe_list(text, key, names)
    character(:), allocatable, intent(inout) :: text
    character(*), intent(in) :: key, names(:)
    integer :: i
    text = text//nl//'    '//key//': ['
    do i = 1,size(names)
      if (i > 1) text = text//', '
      text = text//trim(names(i))
    enddo
    text = text//']'
  end subroutine

  subroutine parse_cia_pair(pair_str, species_names, ind1, ind2, err)
    character(*), intent(in) :: pair_str
    character(*), intent(in) :: species_names(:)
    integer, intent(out) :: ind1
    integer, intent(out) :: ind2
    character(:), allocatable, intent(out) :: err

    integer :: p, nmatch, cand_ind1, cand_ind2, nchar
    character(:), allocatable :: left, right

    ind1 = 0
    ind2 = 0
    nmatch = 0

    nchar = len_trim(pair_str)
    if (nchar < 2) then
      err = 'Could not parse CIA species pair "'//trim(pair_str)//'"'
      return
    endif

    do p = 2,nchar - 1
      if (pair_str(p:p) /= '-') cycle
      left = trim(pair_str(1:p-1))
      right = trim(pair_str(p+1:nchar))
      if (len_trim(left) == 0 .or. len_trim(right) == 0) cycle

      cand_ind1 = findloc(species_names, left, 1)
      cand_ind2 = findloc(species_names, right, 1)
      if (cand_ind1 /= 0 .and. cand_ind2 /= 0) then
        nmatch = nmatch + 1
        ind1 = cand_ind1
        ind2 = cand_ind2
      endif
    enddo

    if (nmatch == 0) then
      err = 'Could not parse CIA species pair "'//trim(pair_str)//'" into two known species.'
      return
    elseif (nmatch > 1) then
      err = 'CIA species pair "'//trim(pair_str)//'" is ambiguous; matched multiple species splits.'
      return
    endif

  end subroutine

  subroutine load_continua(dir, op, gases, model, err)
    character(*), intent(in) :: dir, gases(:)
    type(SettingsOpacity), intent(in) :: op
    type(RadiationModel), intent(inout) :: model
    character(:), allocatable, intent(out) :: err
    character(2*s_str_len+1), allocatable :: names(:)
    character(:), allocatable :: path, pair
    type(Continuum), allocatable :: tables(:)
    integer :: i, j, n
    logical :: found, water

    water = allocated(op%water_continuum)
    if (water) then
      model%water = findloc(gases,'H2O',dim=1)
      if (model%water == 0 .or. size(gases) < 2) then
        err = 'The water continuum requires H2O and at least one other species'
        return
      endif
    endif
    n = 0
    if (enabled(op%cia_bool)) then
      allocate(names(size(gases)**2))
      do i = 1,size(gases)
        do j = 1,size(gases)
          if (i == model%water .or. j == model%water) cycle
          pair = trim(gases(i))//'-'//trim(gases(j))
          inquire(file=dir//'/CIA/'//pair//'.h5',exist=found)
          if (.not.found) cycle
          n = n+1
          names(n) = pair
        enddo
      enddo
    else if (allocated(op%cia)) then
      names = op%cia
      n = size(names)
    endif
    if (allocated(names)) call describe_list(model%description,'CIA',names(:n))
    allocate(model%pair(2,n),tables(n+merge(2,0,water)))
    do i = 1,n
      call parse_cia_pair(names(i),gases,model%pair(1,i),model%pair(2,i),err)
      if (allocated(err)) return
      if (any(model%pair(:,i) == model%water)) then
        err = 'Water continuum and CIA '//trim(names(i))//' would double count opacity'
        return
      endif
      path = dir//'/CIA/'//trim(names(i))//'.h5'
      call read_continuum(path,'log10xs',model%wavl,tables(i),err)
      if (allocated(err)) return
    enddo
    if (water) then
      path = dir//'/water_continuum/'//op%water_continuum//'.h5'
      call read_continuum(path,'log10xs_H2O',model%wavl,tables(n+1),err)
      if (allocated(err)) return
      call read_continuum(path,'log10xs_foreign',model%wavl,tables(n+2),err)
      if (allocated(err)) return
    endif
    call pack_continuum(tables,model)
  end subroutine

  subroutine load_rayleigh(path, op, gases, model, err)
    use fortran_yaml_c, only: YamlFile
    use fortran_yaml_c_types, only: type_dictionary, type_key_value_pair, type_error
    use clima_eqns, only: rayleigh_vardavas
    character(*), intent(in) :: path, gases(:)
    type(SettingsOpacity), intent(in) :: op
    type(RadiationModel), intent(inout) :: model
    character(:), allocatable, intent(out) :: err
    type(YamlFile) :: file
    type(type_key_value_pair), pointer :: pair
    type(type_dictionary), pointer :: entry, data
    type(type_error), allocatable :: issue
    character(s_str_len), allocatable :: names(:)
    integer :: n, i, j
    real(dp) :: a, b, delta

    if (.not.enabled(op%rayleigh_bool) .and. .not.allocated(op%rayleigh)) then
      allocate(model%ray_gas(0),model%rayleigh(0,model%nbands))
      return
    endif
    call file%parse(path,err)
    if (allocated(err)) return
    select type(root => file%root)
    class is (type_dictionary)
      if (enabled(op%rayleigh_bool)) then
        allocate(names(size(gases)))
        n = 0
        pair => root%first
        do while (associated(pair))
          if (any(gases == pair%key)) then
            n = n+1
            names(n) = pair%key
          endif
          pair => pair%next
        enddo
      else
        names = op%rayleigh
        n = size(names)
      endif
      call describe_list(model%description,'rayleigh',names(:n))
      allocate(model%ray_gas(n),model%rayleigh(n,model%nbands))
      do i = 1,n
        model%ray_gas(i) = findloc(gases,names(i),dim=1)
        if (model%ray_gas(i) == 0) then
          err = 'Unknown Rayleigh species '//trim(names(i))
          exit
        endif
        entry => root%get_dictionary(trim(names(i)),required=.true.,error=issue)
        if (allocated(issue)) exit
        data => entry%get_dictionary('data',required=.true.,error=issue)
        if (allocated(issue)) exit
        a = data%get_real('A',error=issue)
        if (allocated(issue)) exit
        b = data%get_real('B',error=issue)
        if (allocated(issue)) exit
        delta = data%get_real('Delta',error=issue)
        if (allocated(issue)) exit
        do j = 1,model%nbands
          model%rayleigh(i,j) = rayleigh_vardavas(a,b,delta,model%wavl(j))
        enddo
      enddo
      if (allocated(issue)) err = path//': '//trim(issue%message)
    class default
      err = 'Expected a dictionary in '//path
    end select
    call file%finalize()
  end subroutine

  subroutine read_opacities(dir, settings, gases, particles, model, ir, sol, err)
    character(*), intent(in) :: dir, gases(:), particles(:)
    type(ClimaSettings), intent(in) :: settings
    type(RadiationModel), intent(out) :: model
    type(RTChannel), intent(out) :: ir, sol
    character(:), allocatable, intent(out) :: err
    type(TableFile) :: bins
    character(:), allocatable :: folder, path
    character(s_str_len), allocatable :: names(:)
    integer :: i, n

    if (.not.allocated(settings%op)) then
      err = 'Missing optical properties'
      return
    endif
    associate(op => settings%op)
      if (.not.allocated(op%k_method)) then
        err = 'Missing k-distributions in optical properties'
        return
      endif
      if (op%k_method /= 'RandomOverlapResortRebin') then
        err = 'Expected RandomOverlapResortRebin'
        return
      endif
      model%ngas = size(gases)
      model%description = 'optical-properties:'//nl//'  k-method: '//op%k_method//nl//'  opacities:'
      folder = dir//'/kdistributions/'
      call select_files(folder,gases,op%k_distributions_bool,op%k_distributions,names)
      if (size(names) == 0) then
        err = 'At least one k-distribution is required'
        return
      endif
      call describe_list(model%description,'k-distributions',names)
      allocate(model%line(size(names)))
      do i = 1,size(names)
        model%line(i)%gas = findloc(gases,names(i),dim=1)
        if (model%line(i)%gas == 0) then
          err = 'Unknown k-distribution species '//trim(names(i))
          return
        endif
        path = folder//trim(names(i))//'.h5'
        call read_line(path,model%line(i),model%wavl,model%weights,err)
        if (allocated(err)) return
      enddo
      model%nbands = size(model%wavl)-1
      call group_grids(model%line)
      call init_mixing(model%mixing,model%weights,err)
      if (allocated(err)) return

      path = folder//'bins.h5'
      if (allocated(settings%wavelength_bins_file)) path = settings%wavelength_bins_file
      call open_file(bins,path,err)
      if (allocated(err)) return
      call read_channel(bins,IRChannel,model%wavl,ir,err)
      if (allocated(err)) return
      call read_channel(bins,SolarChannel,model%wavl,sol,err)
      if (allocated(err)) return
      call load_continua(dir,op,gases,model,err)
      if (allocated(err)) return
      call load_rayleigh(dir//'/rayleigh/rayleigh.yaml',op,gases,model,err)
      if (allocated(err)) return

      folder = dir//'/xsections/'
      call select_files(folder,gases,op%photolysis_bool,op%photolysis_xs,names)
      if (enabled(op%photolysis_bool) .or. allocated(op%photolysis_xs)) then
        call describe_list(model%description,'photolysis-xs',names)
      endif
      allocate(model%photo_gas(size(names)),model%photo(size(names),model%nbands))
      do i = 1,size(names)
        model%photo_gas(i) = findloc(gases,names(i),dim=1)
        if (model%photo_gas(i) == 0) then
          err = 'Unknown photolysis species '//trim(names(i))
          return
        endif
        call read_photo(folder//trim(names(i))//'.h5',model%wavl,model%photo(i,:),err)
        if (allocated(err)) return
      enddo
      if (allocated(op%water_continuum)) then
        model%description = model%description//nl//'    water-continuum: '//op%water_continuum
      endif
      n = 0
      if (allocated(op%particle_xs)) n = size(op%particle_xs)
      allocate(model%particles(n))
      if (n > 0) model%description = model%description//nl//'    particle-xs: ['
      do i = 1,n
        associate(p => op%particle_xs(i))
          model%particles(i)%particle = findloc(particles,p%name,dim=1)
          if (model%particles(i)%particle == 0) then
            err = 'Unknown particle '//p%name
            return
          endif
          path = dir//'/aerosol_xsections/'//p%dat//'/mie_'//p%dat//'.h5'
          call read_particle(path,model%wavl,model%particles(i),err)
          if (allocated(err)) return
          if (i > 1) model%description = model%description//', '
          model%description = model%description//'{name: '//p%name//', data: '//p%dat//'}'
        end associate
      enddo
      if (n > 0) model%description = model%description//']'
    end associate
  end subroutine
end module
