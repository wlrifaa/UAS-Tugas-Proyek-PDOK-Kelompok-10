! ============================================================================
! DELTASIM (Fortran 90) - Simplified & Modernized Port
! SIMULASI NUMERIK PENGENDAPAN SEDIMEN DI MUARA SUNGAI MENGGUNAKAN PENDEKATAN MODEL DELTASIM
! Based on: G. F. Bonham-Carter & A. J. Sutherland (1968),
!           Computer Contribution 24, Kansas Geological Survey.
! ============================================================================
program Percobaan1
  implicit none
  integer, parameter :: dp = selected_real_kind(15, 307)
  real(dp), parameter :: rad_per_deg = 0.017453292519943295_dp

  ! --- Pengaturan Output (Terminal + File TXT) ---
  integer, parameter :: term_unit = 6, file_unit = 10
  integer, parameter :: out_units(2) = (/ term_unit, file_unit /)
  character(len=100) :: out_file = 'output_deltasim.txt'
  integer :: n_out, u_idx, iu, ios

  ! --- Parameter Saluran & Fluida ---
  character(len=60) :: title = ' TEST DECK FOR DELTA SIMULATION'
  character(len=4)  :: units = 'MTRS'
  real(dp) :: slot   = 30.0_dp       ! Lebar mulut sungai (UNITS)
  real(dp) :: slotmm = 30000.0_dp    ! Lebar mulut sungai (mm)
  real(dp) :: stmdep = 3.0_dp        ! Kedalaman sungai (UNITS)
  real(dp) :: stmslp = 0.001_dp      ! Kemiringan saluran
  real(dp) :: darwib = 0.02_dp       ! Koefisien friksi Darcy-Weisbach
  real(dp) :: vonkar = 0.4_dp        ! Konstanta von Karman
  real(dp) :: beta   = 1.0_dp        ! Rasio difusivitas sedimen/momentum
  real(dp) :: avgvel = 0.0_dp        ! Kecepatan rata-rata (UNITS/s)
  real(dp) :: dschrg = 0.0_dp        ! Debit air (UNITS^3/s)
  real(dp) :: gacc   = 9.81_dp       ! Percepatan gravitasi (UNITS/s^2)
  real(dp) :: shrvel = 0.0_dp        ! Kecepatan geser tak berdimensi (U*/V)
  real(dp) :: bwndry = 0.0_dp        ! Batas bawah integrasi (epsilon)
  real(dp) :: vrtinc = 0.0_dp        ! Tebal baris grid sungai
  real(dp) :: sumlod = 0.0_dp, totcld = 0.0_dp
  real(dp) :: zexpon = 0.0_dp, a_param = 0.0_dp
  real(dp) :: timfac = 1.0_dp

  ! --- Parameter Fraksi Sedimen (maks 4) ---
  integer :: nfract = 3
  real(dp) :: diam(5)   = (/1.00_dp, 0.50_dp, 0.25_dp, 0.0_dp, 0.0_dp/)
  real(dp) :: setvel(5) = (/0.0_dp,  0.0_dp,  0.0_dp,  0.0_dp, 0.0_dp/)
  real(dp) :: poros(5)  = (/0.2_dp,  0.2_dp,  0.2_dp,  0.0_dp, 0.0_dp/)
  real(dp) :: densit(5) = (/2.66e6_dp, 2.66e6_dp, 2.66e6_dp, 0.0_dp, 0.0_dp/)
  real(dp) :: sedlod(5) = (/1.0_dp,  5.0_dp,  10.0_dp, 0.0_dp, 0.0_dp/)
  real(dp) :: calcld(5) = 0.0_dp, distmx(5) = 0.0_dp
  real(dp) :: totlod(5) = 0.0_dp, disk(5)   = 0.0_dp

  ! --- Parameter Fasies Standar (maks 10) ---
  integer :: nstand = 5
  character(len=8) :: facnam(10)
  character(len=1) :: facsym(10)
  real(dp) :: stndrd(10,5) = 0.0_dp

  ! --- Kontrol Grid, Waktu, Fanning & Random ---
  integer :: ntim   = 1, lip = 1, kbug = 0
  integer :: nrows  = 14, ncols = 16
  real(dp) :: celsiz = 0.0_dp, grdopt = 1.0_dp
  integer :: nrowsg = 10, ncolsg = 10
  real(dp) :: delti = 0.0_dp, deltj = 7.5_dp, delang = 180.0_dp
  integer :: kdel = 3
  integer :: nsm = 0, ix = 99, iextra = 3
  integer :: ksrf = 1, kpoint = 6
  real(dp) :: fandev = 10.0_dp, fanlim = 20.0_dp
  integer :: numfan = 10
  integer  :: ii, jj, kk_pt, ii_tmp, jj_tmp

  ! --- Array Utama ---
  real(dp), allocatable :: depth(:,:), deplim(:,:), temp(:,:,:)
  real(dp), allocatable :: disc(:,:)
  real(dp) :: xd(50)=0.0_dp, yd(50)=0.0_dp, yf(50)=0.0_dp
  real(dp) :: xlip(50)=0.0_dp, ylip(50)=0.0_dp
  real(dp) :: hyt(50)=0.0_dp, sumznd(50)=0.0_dp, sumzfe(50)=0.0_dp
  integer  :: klist(50)=0, nlip(50)=0
  real(dp) :: fanang(10)=0.0_dp, fantim(10)=0.0_dp
  real(dp) :: xstor(50,50,5)=0.0_dp, ystor(50,50,5)=0.0_dp
  real(dp) :: xtx(100)=0.0_dp, yty(100)=0.0_dp
  integer  :: isave(50)=0, jsave(50)=0, numlip=0

  ! --- Variabel Lokal ---
  integer :: nt, l, i, j, k, kk, kkr, m, iex, nz, m_idx
  real(dp) :: dt, thik, diff, gtot, h, da, b_val, c_val, a_val, d_val, e_val, f_val
  real(dp) :: sina(10), cosa(10), xt, yt, ri, rj, amount

  ! Inisialisasi fasies standar sesuai Tabel 3
  facnam(1) = 'V.COARSE'; facsym(1) = '$'; stndrd(1,1:3) = (/0.10_dp, 0.45_dp, 0.45_dp/)
  facnam(2) = 'COARSE  '; facsym(2) = '*'; stndrd(2,1:3) = (/0.00_dp, 0.30_dp, 0.70_dp/)
  facnam(3) = 'MEDIUM  '; facsym(3) = '+'; stndrd(3,1:3) = (/0.00_dp, 0.20_dp, 0.80_dp/)
  facnam(4) = 'FINE    '; facsym(4) = '-'; stndrd(4,1:3) = (/0.00_dp, 0.10_dp, 0.90_dp/)
  facnam(5) = 'V.FINE  '; facsym(5) = '='; stndrd(5,1:3) = (/0.00_dp, 0.00_dp, 1.00_dp/)

  allocate(depth(50,16), deplim(50,16), temp(50,16,5), disc(5,50))
  depth  = 50.0_dp  ! Kedalaman awal seragam 50 m (Tabel 3)
  deplim = 0.0_dp
  temp   = 0.0_dp
  disc   = 0.0_dp

  ! Buka file output TXT
  open(unit=file_unit, file=trim(out_file), status='replace', action='write', iostat=ios)
  if (ios == 0) then
    n_out = 2
  else
    n_out = 1
    write(*,'(A,A)') ' PERINGATAN: Gagal membuat file output: ', trim(out_file)
  end if

  ! 1. Hitung parameter saluran & profil debit (CHANEL)
  call run_chanel()

  ! Cetak Tabel 4: Channel Characteristics
  a_val = stmdep * slot ! Kedalaman aliran sungai
  b_val = bwndry * slot ! Batas bawah integrasi vertikal di atas dasar
  c_val = shrvel * avgvel ! Kecepatan geser dalam skala slot
  d_val = c_val * slot ! Kecepatan geser dalam skala satuan fisik
  e_val = avgvel * slot ! Kecepatan aliran rata-rata
  f_val = dschrg * slot**3 ! Debit aliran sungai
  do u_idx = 1, n_out
    iu = out_units(u_idx)
    write(iu,'(A)') trim(title)
    write(iu,'(/,A)') ' CHANNEL CHARACTERISTICS                    SLOTS                ' // units
    write(iu,'(A,F12.5,10X,F12.5)') '  DEPTH                           ', stmdep, a_val
    write(iu,'(A,22X,F12.5)')       '  SLOPE                           ', stmslp
    write(iu,'(A,22X,F12.5)')       '  DARCY WEISBACH FRICTION COEFF.  ', darwib
    write(iu,'(A,22X,F12.5)')       '  VON KARMAN CONSTANT             ', vonkar
    write(iu,'(A,ES14.5,8X,ES14.5)')'  NOMINAL LOWER BOUNDARY          ', bwndry, b_val
    write(iu,'(A,ES14.5,8X,F12.5)') '  SHEAR VELOCITY (PER SEC)        ', shrvel, d_val
    write(iu,'(A,ES14.5,8X,F12.5)') '  AVERAGE VELOCITY (PER SEC)      ', avgvel, e_val
    write(iu,'(A,ES14.5,8X,F12.5)') '  WATER DISCHARGE (PER SEC)       ', dschrg, f_val
  end do

  ! Cetak Tabel 5: Grid & Jarak Maksimum
  do u_idx = 1, n_out
    iu = out_units(u_idx)
    write(iu,'(/,A)') ' SIZE OF SIMULATION RUN'
    write(iu,'(A,I5)')              '  NUMBER OF TIME INCREMENTS : ', ntim
    write(iu,'(A,I3,A,I3,A)')       '  SIZE OF MAIN GRID         : ', nrows, ' ROWS x ', ncols, ' COLS'
    write(iu,'(A,F10.5,A,F10.5,A)') '  LENGTH OF CELL SIDE       : ', celsiz, ' SLOTS (', celsiz*slot, ' '//trim(units)//')'
    write(iu,'(A,F12.5,A)')         '  AREA OF MAIN GRID         : ', real(nrows*ncols,dp)*(celsiz*slot)**2, ' SQ '//trim(units)
    write(iu,'(A,I3,A,I3,A)')       '  SIZE OF RIVER GRID        : ', nrowsg, ' ROWS x ', ncolsg, ' COLS'
    write(iu,'(A,F6.1,A,F6.1,A,F7.2,A)') '  RIVER MOUTH (ROW,COL,AZ)  : (', delti, ',', deltj, '), ', delang, ' DEG'
  end do
  delang = delang * rad_per_deg

  do u_idx = 1, n_out
    iu = out_units(u_idx)
    write(iu,'(/,A)') ' MAXIMUM DISTANCE OF TRAVEL ALONG JET CENTRELINE'
    write(iu,'(A)')   '  FRAC   DIAM(MM)   DIST(SLOTS)   DIST(' // trim(units) // ')'
    do l = 1, nfract
      write(iu,'(I5,F11.5,F14.5,F15.5)') l, diam(l), distmx(l), distmx(l)*slot
    end do
  end do

  ! Cetak Tabel 6: Total Sediment Load
  do u_idx = 1, n_out
    iu = out_units(u_idx)
    write(iu,'(/,A)') ' TOTAL SEDIMENT LOAD (GRAMS/YEAR - MEYER-PETER)'
    write(iu,'(A)')   '  FRAC   DIAM(MM)      GIVEN LOAD        CALCULATED LOAD'
    do l = 1, nfract
      write(iu,'(I5,F11.5,2ES18.5)') l, diam(l), sedlod(l), calcld(l)
    end do
    write(iu,'(A,2ES18.5)') '  TOTALS          ', sumlod, totcld
  end do

  if (sumlod <= 10000.0_dp) then
    sedlod(1:nfract) = calcld(1:nfract)
  end if

  ! Konversi beban ke tebal sel-kuadrat (cell-square thickness)
  b_val = (celsiz * slot)**2
  do u_idx = 1, n_out
    iu = out_units(u_idx)
    write(iu,'(/,A)') ' SEDIMENT CHARACTERISTICS'
  end do
  do l = 1, nfract
    da = sedlod(l)
    sedlod(l) = da * timfac / ((1.0_dp - poros(l)) * densit(l) * b_val)
    a_val = setvel(l) * avgvel * slot
    do u_idx = 1, n_out
      iu = out_units(u_idx)
      write(iu,'(A,I2,A,ES12.5,A,F10.5,A,F6.3,A,ES12.5)') &
        '  FRAC ', l, ': LOAD=', da, ' g/yr | THICK=', sedlod(l), ' '//trim(units)// &
        ' | DIAM=', diam(l), ' mm | W_S=', a_val
    end do
  end do

  ! Cetak Tabel 8: Profil Debit Sedimen
  do u_idx = 1, n_out
    iu = out_units(u_idx)
    write(iu,'(/,A)') ' SEDIMENT DISCHARGE PROFILE AT CHANNEL ORIFICE (CELL THICKNESS/'//trim(units)//')'
    write(iu,'(A)')   '  ROW    HEIGHT       FRAC 1         FRAC 2         FRAC 3'
    do m_idx = 1, nrowsg
      kkr = nrowsg - m_idx + 1
      h = (real(kkr,dp)*vrtinc - vrtinc/2.0_dp + bwndry) * slot
      write(iu,'(I5,F10.5,4ES15.5)') kkr, h, (disc(l,kkr), l=1,nfract)
    end do
    write(iu,'(A,4ES15.5)') '  TOTAL FOR COL  ', (totlod(l), l=1,nfract)
  end do
  totlod(1:nfract) = totlod(1:nfract) * 2.0_dp * real(ncolsg,dp)
  do u_idx = 1, n_out
    iu = out_units(u_idx)
    write(iu,'(A,4ES15.5)') '  TOTAL FOR GRID ', (totlod(l), l=1,nfract)
  end do

  ! 2. Hitung Limiting Depth Surface / LDS (SURFAC - Tabel 9)
  call run_surfac(ksrf, kpoint)

  ! 3. Hitung Posisi & Durasi Kipas / Fan (FANJ - Tabel 10)
  call run_fanj()

  ! 4. Loop Deposisi Dinamis (DPOSIT)
  disc(1:nfract, 1:nrowsg) = disc(1:nfract, 1:nrowsg) / real(iextra, dp)
  do m = 1, numfan
    sina(m) = sin(fanang(m))
    cosa(m) = cos(fanang(m))
  end do

  do nt = 1, ntim
    call run_trajec(nt)
    gtot = 0.0_dp

    do l = 1, nfract
      totlod(l) = 0.0_dp
      temp(1:nrows, 1:ncols, l) = 0.0_dp

      do k = 1, ncolsg
        if (klist(k) == 0) cycle
        do kk = 1, nrowsg
          call run_trmnus(xstor(kk,k,l), ystor(kk,k,l), k, kk, l, nz)
        end do
      end do

      do kk = 1, nrowsg
        do k = 1, ncolsg
          call run_pepper(k, kk, l)
          do iex = 1, iextra
            do m = 1, numfan
              xt = xtx(iex)*cosa(m) - yty(iex)*sina(m)
              yt = xtx(iex)*sina(m) + yty(iex)*cosa(m)
              amount = disc(l,kk) * fantim(m) / timfac

              ! Sisi kanan sumbu jet
              call run_coord(xt, yt, i, j, ri, rj, 1.0_dp, 0)
              if (i >= 1 .and. i <= nrows .and. j >= 1 .and. j <= ncols) then
                temp(i,j,l) = temp(i,j,l) + amount
                totlod(l)   = totlod(l) + amount
              end if

              ! Sisi kiri (cermin) sumbu jet
              call run_coord(xt, yt, i, j, ri, rj, -1.0_dp, 0)
              if (i >= 1 .and. i <= nrows .and. j >= 1 .and. j <= ncols) then
                temp(i,j,l) = temp(i,j,l) + amount
                totlod(l)   = totlod(l) + amount
              end if
            end do
          end do
        end do
      end do
      gtot = gtot + totlod(l)
    end do

    if (nsm > 0) call run_smooth()

    dt = timfac
    if (lip > 0) call run_deltim(dt, 0, nt)

    temp(1:nrows, 1:ncols, 1:nfract) = temp(1:nrows, 1:ncols, 1:nfract) * dt / timfac

    ! Perbarui kedalaman air & pangkas bila melebihi LDS
    do i = 1, nrows
      do j = 1, ncols
        thik = sum(temp(i,j,1:nfract))
        depth(i,j) = depth(i,j) - thik
        if (depth(i,j) + 0.0001_dp <= deplim(i,j)) then
          diff = deplim(i,j) - depth(i,j)
          depth(i,j) = deplim(i,j)
          if (thik >= 0.00001_dp) then
            temp(i,j,1:nfract) = temp(i,j,1:nfract) - temp(i,j,1:nfract) * diff / thik
          end if
        end if
      end do
    end do

    ! Cetak Tabel 12: Sediment Budget
    do u_idx = 1, n_out
      iu = out_units(u_idx)
      write(iu,'(/,A,I3,A,F10.5,A)') ' SEDIMENT BUDGET - TIME INCREMENT ', nt, ' | DURATION = ', dt, ' YEARS'
    end do
    do l = 1, nfract
      totlod(l) = totlod(l) * dt / timfac
      do u_idx = 1, n_out
        iu = out_units(u_idx)
        write(iu,'(A,I2,A,F10.2,A)') '  SIZE ', l, ': THICKNESS = ', totlod(l), ' ' // trim(units)
      end do
    end do
    gtot = gtot * dt / timfac
    do u_idx = 1, n_out
      iu = out_units(u_idx)
      write(iu,'(A,F10.2,A)') '  TOTAL  : THICKNESS = ', gtot, ' ' // trim(units)
    end do

    ! Cetak Peta ASCII: Ketebalan (Gbr 14), Fasies (Gbr 15), Kedalaman (Gbr 16)
    call print_maps(nt)
  end do

  ! Tutup file output TXT
  if (n_out == 2) then
    close(file_unit)
    write(*,'(/,A)') ' Output juga berhasil disimpan ke file: ' // trim(out_file)
  end if

contains

  ! --- Generator Acak RANDU klasik (IBM 360) ---
  subroutine randu_f90(seed, yfl)
    integer, intent(inout) :: seed
    real(dp), intent(out)  :: yfl
    integer :: iy
    iy = seed * 65539
    if (iy < 0) iy = iy + 2147483647 + 1
    seed = iy
    yfl = real(iy, dp) * 0.4656613e-9_dp
  end subroutine randu_f90

  ! --- Fungsi Konsentrasi Sedimen FINT(Z) ---
  real(dp) function fint_fn(z)
    real(dp), intent(in) :: z
    real(dp) :: b_loc
    fint_fn = 1.0_dp + a_param * (1.0_dp + log(z / stmdep))
    b_loc = 0.0_dp
    if (stmdep > z) b_loc = (stmdep / z - 1.0_dp)**zexpon
    fint_fn = fint_fn * b_loc
  end function fint_fn

  ! --- Integrasi Romberg (ROMBUG) ---
  real(dp) function rombug(a_lim, b_lim, eps)
    real(dp), intent(in) :: a_lim, b_lim, eps
    real(dp) :: t(15), r_len, val, u_sum, s_step, x_pt
    integer  :: i_it, j_it, n_sub, n2, n21, k_mul, l_idx

    r_len = b_lim - a_lim
    val   = (fint_fn(a_lim) + fint_fn(b_lim)) * 0.5_dp
    t(1)  = val
    n_sub = 1

    do i_it = 1, 14
      u_sum  = 0.0_dp
      n2     = n_sub + n_sub
      s_step = r_len / real(n2, dp)
      n21    = n2 - 1
      do j_it = 1, n21, 2
        x_pt  = a_lim + real(j_it, dp) * s_step
        u_sum = u_sum + fint_fn(x_pt)
      end do
      t(i_it + 1) = (u_sum / real(n_sub, dp) + t(i_it)) * 0.5_dp
      k_mul = 1
      l_idx = i_it + 1
      do j_it = 1, i_it
        l_idx = l_idx - 1
        k_mul = k_mul * 4
        t(l_idx) = t(l_idx + 1) + (t(l_idx + 1) - t(l_idx)) / real(k_mul - 1, dp)
      end do
      n_sub = n2
      if (abs(val - t(1)) <= eps * abs(t(1)) .and. n_sub /= 1) exit
      val = t(1)
    end do
    rombug = t(1) * r_len
  end function rombug

  ! --- Rumus Kecepatan Jatuh Rubey (1933) ---
  real(dp) function rubey_setvel(diam_loc, slotmm_loc, avgvel_loc)
    real(dp), intent(in) :: diam_loc, slotmm_loc, avgvel_loc
    rubey_setvel = (6.666667_dp / diam_loc) * (sqrt(247.47_dp * diam_loc**3 + 1.0_dp) - 1.0_dp) &
                   / (slotmm_loc * avgvel_loc)
  end function rubey_setvel

  ! --- CHANEL: Parameter Hidraulika & Profil Sedimen ---
  subroutine run_chanel()
    integer :: l_i, kk_i, nnx
    real(dp) :: htc, csctyr, clbtgm, cmmtft, slotft, avdiam
    real(dp) :: c_fac, d_area, s_val, b_fac, h_lo, h_hi

    stmdep = stmdep / slot
    gacc   = gacc / slot
    celsiz = celsiz / slot
    dschrg = dschrg / slot**3
    avgvel = avgvel / slot

    if (dschrg >= 1.0e-6_dp) then
      avgvel = dschrg / stmdep
      stmslp = avgvel**2 * darwib / (8.0_dp * gacc * stmdep)
    else if (avgvel >= 1.0e-9_dp) then
      dschrg = avgvel * stmdep
      stmslp = avgvel**2 * darwib / (8.0_dp * gacc * stmdep)
    else
      avgvel = sqrt(8.0_dp * gacc * stmdep * stmslp / darwib)
      dschrg = avgvel * stmdep
    end if

    shrvel = sqrt(darwib / 8.0_dp)
    bwndry = 4.0_dp * diam(1) / slotmm

    do l_i = 1, nfract
      if (setvel(l_i) > 0.0_dp) setvel(l_i) = setvel(l_i) / (slot * avgvel)
    end do

    htc = stmdep - bwndry + shrvel * bwndry * log(stmdep / bwndry) / vonkar
    do l_i = 1, nfract
      if (setvel(l_i) < 1.0e-8_dp) setvel(l_i) = rubey_setvel(diam(l_i), slotmm, avgvel)
      if (htc <= setvel(l_i) * 5.248_dp) then
        distmx(l_i) = htc / setvel(l_i)
      else
        distmx(l_i) = ((htc / setvel(l_i) - 1.749_dp) * 3.436_dp)**0.666667_dp
      end if
    end do

    if (grdopt >= 0.01_dp) then
      kdel = int(delang / 90.0_dp + 1.5_dp)
      if (celsiz < 1.0e-8_dp) then
        nnx = nrows
        if (mod(kdel, 2) == 0) nnx = ncols
        celsiz = distmx(nfract) / (real(nnx, dp) * grdopt)
      else
        if (mod(kdel, 2) /= 0) then
          nrows = min(50, int(distmx(nfract) / (celsiz * grdopt) + 0.5_dp))
        else
          ncols = min(16, int(distmx(nfract) / (celsiz * grdopt)))
        end if
      end if
    end if

    ! Rumus Meyer-Peter untuk beban sedimen total (g/tahun)
    csctyr = 3.1536e7_dp
    clbtgm = 453.5923_dp
    cmmtft = 0.003281_dp
    slotft = slotmm * cmmtft
    sumlod = sum(sedlod(1:nfract))
    avdiam = 0.0_dp
    do l_i = 1, nfract
      avdiam = avdiam + diam(l_i) * cmmtft * sedlod(l_i) / sumlod
    end do
    totcld = ((39.25_dp * (dschrg * slotft**2)**0.66667_dp * stmslp - 9.95_dp * avdiam)**1.5_dp) &
             * clbtgm * csctyr * slotft
    calcld(1:nfract) = totcld * sedlod(1:nfract) / sumlod

    ! Profil debit sedimen per baris grid sungai
    vrtinc  = (stmdep - bwndry) / real(nrowsg, dp)
    a_param = shrvel / vonkar
    d_area  = (celsiz * slot)**2

    do l_i = 1, nfract
      zexpon = setvel(l_i) / (vonkar * shrvel * beta)
      c_fac  = timfac / ((1.0_dp - poros(l_i)) * densit(l_i) * d_area)
      totlod(l_i) = 0.0_dp
      disk(l_i)   = rombug(bwndry, stmdep, 1.0e-4_dp)
      s_val       = sedlod(l_i)
      if (sumlod < 10000.0_dp) s_val = calcld(l_i)
      b_fac = s_val * c_fac / (disk(l_i) * real(2 * ncolsg, dp))
      h_lo  = bwndry
      do kk_i = 1, nrowsg
        h_hi = h_lo + vrtinc
        disc(l_i, kk_i) = rombug(h_lo, h_hi, 1.0e-4_dp) * b_fac
        totlod(l_i)     = totlod(l_i) + disc(l_i, kk_i)
        h_lo = h_hi
      end do
    end do

    ! Ruas kiri Persamaan (11)
    h_lo = bwndry + vrtinc / 2.0_dp
    do kk_i = 1, nrowsg
      hyt(kk_i) = h_lo - bwndry + (shrvel / vonkar) * (h_lo * log(h_lo / stmdep) &
                  + bwndry * log(stmdep / bwndry))
      h_lo = h_lo + vrtinc
    end do
  end subroutine run_chanel

  ! --- COORD: Transformasi Koordinat Jet <-> Grid Akuntansi ---
  subroutine run_coord(ax, ay, ii, jj, r_i, r_j, sgn, kon)
    real(dp), intent(inout) :: ax, ay, r_i, r_j
    real(dp), intent(in)    :: sgn
    integer,  intent(inout) :: ii, jj
    integer,  intent(in)    :: kon
    real(dp) :: x_c, y_c

    if (kon == 0) then
      x_c = ax / celsiz
      y_c = ay / celsiz
      select case (kdel)
      case (1, 5)
        r_i = delti - x_c;       r_j = deltj + y_c * sgn
      case (2)
        r_i = delti + y_c * sgn; r_j = deltj + x_c
      case (3)
        r_i = delti + x_c;       r_j = deltj - y_c * sgn
      case (4)
        r_i = delti - y_c * sgn; r_j = deltj - x_c
      end select
      ii = int(r_i + 1.0_dp)
      jj = int(r_j + 1.0_dp)
    else
      if (kon == 1) then
        r_i = real(ii, dp) - 0.5_dp
        r_j = real(jj, dp) - 0.5_dp
      end if
      select case (kdel)
      case (1, 5)
        ax = delti - r_i; ay = r_j - deltj
      case (2)
        ax = r_j - deltj; ay = r_i - delti
      case (3)
        ax = r_i - delti; ay = deltj - r_j
      case (4)
        ax = deltj - r_j; ay = delti - r_i
      end select
      ax = ax * celsiz
      ay = ay * celsiz
    end if
  end subroutine run_coord

  ! --- SURFAC: Limiting Depth Surface (LDS) ---
  subroutine run_surfac(ksrf_loc, kpt_loc)
    integer, intent(in) :: ksrf_loc, kpt_loc
    real(dp) :: sdep, rinc, r_i, r_j, x_loc, y_loc, ex_val
    integer  :: ii, jj, kk, u_i, iu_loc

    sdep = stmdep * slot
    if (ksrf_loc < 1) then
      deplim(1:nrows, 1:ncols) = sdep
      return
    end if

    do u_i = 1, n_out
      iu_loc = out_units(u_i)
      write(iu_loc,'(/,A)') ' LIMITING DEPTH SURFACE (MTRS)'
    end do
    rinc = 1.0_dp / real(max(1, kpt_loc - 1), dp)
    do ii = 1, nrows
      do jj = 1, ncols
        deplim(ii, jj) = 0.0_dp
        r_i = real(ii, dp) - 0.5_dp
        r_j = real(jj, dp) - 0.5_dp
        do kk = 1, kpt_loc
          if (kpt_loc > 1) then
            if (mod(kdel, 2) /= 0) then
              r_j = real(jj, dp) - 1.0_dp + real(kk - 1, dp) * rinc
            else
              r_i = real(ii, dp) - 1.0_dp + real(kk - 1, dp) * rinc
            end if
          end if
          call run_coord(x_loc, y_loc, ii_tmp, jj_tmp, r_i, r_j, 1.0_dp, 2)
          y_loc = abs(y_loc)
          if (x_loc < 5.248_dp) then
            if (x_loc < (5.248_dp - 10.496_dp * y_loc)) then
              deplim(ii, jj) = deplim(ii, jj) + sdep
            else if (x_loc > 0.0_dp .and. y_loc < 0.5375_dp * x_loc) then
              ex_val = min(5.0_dp, 18.4_dp * (0.096_dp + (y_loc - 0.5_dp) / x_loc)**2)
              deplim(ii, jj) = deplim(ii, jj) + sdep / (10.0_dp**ex_val)
            end if
          else if (y_loc < 0.5375_dp * x_loc) then
            deplim(ii, jj) = deplim(ii, jj) + sdep * (10.0_dp**(0.36_dp - 18.4_dp * y_loc**2 / x_loc**2)) / sqrt(x_loc)
          end if
        end do
        deplim(ii, jj) = deplim(ii, jj) / real(kpt_loc, dp)
      end do
      do u_i = 1, n_out
        iu_loc = out_units(u_i)
        write(iu_loc,'(I3,16F6.2)') ii, (deplim(ii, jj), jj=1,ncols)
      end do
    end do
  end subroutine run_surfac

  ! --- FANJ: Posisi & Durasi Kipas (Gaussian) ---
  subroutine run_fanj()
    real(dp) :: fantot, sum_r, yfl
    integer  :: mm, nn, u_i, iu_loc

    if (numfan <= 1) then
      numfan = 1
      fanang(1) = 0.0_dp
      fantim(1) = timfac
      return
    end if
    fantot = 0.0_dp
    do mm = 1, numfan
      do
        sum_r = 0.0_dp
        do nn = 1, 12
          call randu_f90(ix, yfl)
          sum_r = sum_r + yfl
        end do
        fanang(mm) = (sum_r - 6.0_dp) * fandev
        if (abs(fanang(mm)) <= fanlim) exit
      end do
      fantim(mm) = exp(-abs(fanang(mm)) / (2.0_dp * fandev))
      fanang(mm) = fanang(mm) * rad_per_deg
      fantot     = fantot + fantim(mm)
    end do
    fantim(1:numfan) = fantim(1:numfan) * timfac / fantot

    do u_i = 1, n_out
      iu_loc = out_units(u_i)
      write(iu_loc,'(/,A)') ' FAN POSITIONS (GAUSSIAN)'
      write(iu_loc,'(A)')   '   NO     ANGLE     AZIMUTH   DURATION(YR)'
      do mm = 1, numfan
        write(iu_loc,'(I5,2F10.3,F14.3)') mm, fanang(mm)/rad_per_deg, (delang+fanang(mm))/rad_per_deg, fantim(mm)
      end do
    end do
  end subroutine run_fanj

  ! --- TRAJEC: Konstanta Lintasan & Bibir Delta ---
  subroutine run_trajec(nt_loc)
    integer, intent(in) :: nt_loc
    real(dp) :: add_s, hrzinc, sigmam, sigmas, r_val, step_s
    real(dp) :: a_s, b_s, c_s, ydk2, xlow, dxx, xhigh, r_i, r_j
    integer  :: kk, ii, jj, it, u_i, iu_loc

    add_s  = 0.005_dp
    hrzinc = 0.5_dp / real(ncolsg, dp)
    sigmam = 0.572032_dp
    sigmas = beta * 0.572032_dp
    r_val  = sqrt(0.5_dp * (1.0_dp / sigmam**2 + 1.0_dp / sigmas**2))
    step_s = celsiz / 20.0_dp

    do kk = 1, ncolsg
      klist(kk) = 0
      if (nt_loc == 1) then
        klist(kk) = 1
        yd(kk) = real(kk, dp) * hrzinc - hrzinc / 2.0_dp
        xd(kk) = 5.248_dp - yd(kk) * 10.496_dp

        a_s = yd(kk)
        if (kk > 1) a_s = yf(kk - 1)
        ydk2 = yd(kk) * 2.0_dp
        yf(kk) = a_s
        do it = 1, 200
          if (erf_f90((a_s + add_s * real(it, dp)) * r_val) >= ydk2) then
            yf(kk) = a_s + add_s * real(it - 1, dp)
            exit
          end if
        end do
        xlip(kk) = 0.0_dp
        ylip(kk) = yd(kk)
        nlip(kk) = 3
      else if (lip >= 1) then
        a_s = (yf(kk) - yd(kk)) / (5.248_dp - xd(kk))
        b_s = yf(kk) / 5.248_dp
        do
          call run_coord(xlip(kk), ylip(kk), ii, jj, r_i, r_j, 1.0_dp, 0)
          if (ii < 1 .or. ii > nrows .or. jj < 1 .or. jj > ncols) exit
          if (depth(ii, jj) > deplim(ii, jj)) exit
          xlip(kk) = xlip(kk) + step_s
          klist(kk) = 1
          if (xlip(kk) < xd(kk)) then
            ylip(kk) = yd(kk); nlip(kk) = 3
          else if (xlip(kk) < 5.248_dp) then
            ylip(kk) = yd(kk) + (xlip(kk) - xd(kk)) * a_s; nlip(kk) = 2
          else
            ylip(kk) = xlip(kk) * b_s; nlip(kk) = 1
          end if
        end do
      end if

      if (klist(kk) >= 1) then
        sumznd(kk) = 0.0_dp
        if (nlip(kk) == 3) sumznd(kk) = max(0.0_dp, xd(kk) - xlip(kk))
        sumzfe(kk) = 0.0_dp
        if (nlip(kk) >= 2) then
          xlow  = merge(xlip(kk), xd(kk), nlip(kk) == 2)
          a_s   = (yf(kk) - yd(kk)) / (5.248_dp - xd(kk))
          dxx   = 0.05_dp
          xhigh = 5.248_dp - dxx / 2.0_dp
          c_s   = xlow - dxx / 2.0_dp
          do
            c_s = c_s + dxx
            b_s = (a_s * (c_s - xd(kk)) + yd(kk) - 0.5_dp) / c_s
            sumzfe(kk) = sumzfe(kk) + 10.0_dp**(min(18.4_dp * (0.096_dp + b_s)**2, 3.0_dp)) * dxx
            if (c_s >= xhigh) exit
          end do
        end if
      end if
    end do

    do u_i = 1, n_out
      iu_loc = out_units(u_i)
      write(iu_loc,'(/,A,I3)') ' TRAJECTORY CONSTANTS - TIME INCREMENT ', nt_loc
      write(iu_loc,'(A)') '   K       XD        YD        YF      XLIP      YLIP  NLIP     SUMZND      SUMZFE'
      do kk = 1, ncolsg
        write(iu_loc,'(I4,5F10.5,I5,2F12.5)') kk, xd(kk), yd(kk), yf(kk), xlip(kk), ylip(kk), &
                                              nlip(kk), sumznd(kk), sumzfe(kk)
      end do
    end do
  end subroutine run_trajec

  ! --- TRMNUS: Koordinat Terminal Partikel Nominal ---
  subroutine run_trmnus(xt_out, yt_out, k_i, kk_i, l_i, nz_out)
    real(dp), intent(out) :: xt_out, yt_out
    integer,  intent(in)  :: k_i, kk_i, l_i
    integer,  intent(out) :: nz_out
    real(dp) :: a_v, xlow, dx, s_v, t_v, b_v, c_v

    a_v = hyt(kk_i) / setvel(l_i)
    if (a_v <= sumznd(k_i)) then
      nz_out = 3
      xlow   = merge(xlip(k_i), 0.0_dp, nlip(k_i) == 3)
      xt_out = a_v + xlow
      yt_out = yd(k_i)
    else if (a_v <= sumznd(k_i) + sumzfe(k_i)) then
      nz_out = 2
      xlow   = merge(xlip(k_i), xd(k_i), nlip(k_i) == 2)
      dx     = 0.05_dp
      xt_out = xlow - dx / 2.0_dp
      s_v    = 0.0_dp
      t_v    = a_v - sumznd(k_i)
      b_v    = (yf(k_i) - yd(k_i)) / (5.248_dp - xd(k_i))
      do
        xt_out = xt_out + dx
        c_v = (b_v * (xt_out - xd(k_i)) + yd(k_i) - 0.5_dp) / xt_out
        s_v = s_v + 10.0_dp**(18.4_dp * (0.096_dp + c_v)**2) * dx
        if (s_v >= t_v) exit
      end do
      yt_out = (yf(k_i) - yd(k_i)) * (xt_out - xd(k_i)) / (5.248_dp - xd(k_i)) + yd(k_i)
    else
      nz_out = 1
      xlow   = merge(xlip(k_i)**1.5_dp, 12.02_dp, nlip(k_i) == 1)
      b_v    = 10.0_dp**(0.36_dp - 18.4_dp * yf(k_i)**2 / 27.5415_dp)
      xt_out = (1.5_dp * b_v * (a_v - sumznd(k_i) - sumzfe(k_i)) + xlow)**0.666667_dp
      yt_out = xt_out * yf(k_i) / 5.248_dp
    end if
  end subroutine run_trmnus

  ! --- PEPPER: Penyebaran Titik Acak Sekitar Titik Nominal ---
  subroutine run_pepper(k_i, kk_i, l_i)
    integer, intent(in) :: k_i, kk_i, l_i
    real(dp) :: xrange, yrange, yfl
    integer  :: ie

    if (kk_i == 1) then
      xrange = xstor(kk_i+1, k_i, l_i) - xstor(kk_i, k_i, l_i)
    else if (kk_i == nrowsg) then
      xrange = xstor(kk_i, k_i, l_i) - xstor(kk_i-1, k_i, l_i)
    else
      xrange = (xstor(kk_i+1, k_i, l_i) - xstor(kk_i-1, k_i, l_i)) * 0.5_dp
    end if
    do ie = 1, iextra
      call randu_f90(ix, yfl)
      xtx(ie) = (yfl - 0.5_dp) * xrange + xstor(kk_i, k_i, l_i)
    end do

    if (k_i == 1) then
      yrange = ystor(kk_i, k_i+1, l_i) - ystor(kk_i, k_i, l_i)
    else if (k_i == ncolsg) then
      yrange = ystor(kk_i, k_i, l_i) - ystor(kk_i, k_i-1, l_i)
    else
      yrange = (ystor(kk_i, k_i+1, l_i) - ystor(kk_i, k_i-1, l_i)) * 0.5_dp
    end if
    do ie = 1, iextra
      call randu_f90(ix, yfl)
      yty(ie) = (yfl - 0.5_dp) * yrange + ystor(kk_i, k_i, l_i)
    end do
  end subroutine run_pepper

  ! --- DELTIM: Langkah Waktu Terkecil Pengisi Sel Margin ---
  subroutine run_deltim(dt_out, kon, nt_loc)
    real(dp), intent(out) :: dt_out
    integer,  intent(in)  :: kon, nt_loc
    real(dp) :: holdt, thik_loc, dt_loc
    integer  :: ii, jj, kk, sw
    logical  :: is_full

    if (kon == 1) return
    if (nt_loc == 1) numlip = 0
    holdt = 100.0_dp

    do sw = 0, 1
      do ii = 1, nrows
        do jj = 1, ncols
          is_full = .false.
          do kk = 1, numlip
            if (isave(kk) == ii .and. jsave(kk) == jj) is_full = .true.
          end do
          if (is_full) cycle
          thik_loc = sum(temp(ii, jj, 1:nfract))
          if (thik_loc < 1.0e-6_dp) cycle
          dt_loc = (depth(ii, jj) - deplim(ii, jj) + 0.0001_dp) * timfac / thik_loc
          if (sw == 0) then
            if (dt_loc < holdt) holdt = dt_loc
          else
            if (abs(dt_loc - holdt) < 1.0e-12_dp .and. numlip < 50) then
              numlip = numlip + 1
              isave(numlip) = ii
              jsave(numlip) = jj
            end if
          end if
        end do
      end do
    end do
    dt_out = holdt
  end subroutine run_deltim

  ! --- SMOOTH: Running Average Opsional ---
  subroutine run_smooth()
    real(dp) :: dum(50)
    integer  :: nstart, nstop, ll, ii, jj, mm, idx

    nstart = (nsm + 1) / 2
    if (mod(kdel, 2) /= 0) then
      nstop = nrows - nstart + 1
      do ll = 1, nfract
        do jj = 1, ncols
          do ii = nstart, nstop
            dum(ii) = 0.0_dp
            do mm = 1, nsm
              idx = ii + mm - nstart
              dum(ii) = dum(ii) + temp(idx, jj, ll)
            end do
            dum(ii) = dum(ii) / real(nsm, dp)
          end do
          temp(nstart:nstop, jj, ll) = dum(nstart:nstop)
        end do
      end do
    else
      nstop = ncols - nstart + 1
      do ll = 1, nfract
        do ii = 1, nrows
          do jj = nstart, nstop
            dum(jj) = 0.0_dp
            do mm = 1, nsm
              idx = jj + mm - nstart
              dum(jj) = dum(jj) + temp(ii, idx, ll)
            end do
            dum(jj) = dum(jj) / real(nsm, dp)
          end do
          temp(ii, nstart:nstop, ll) = dum(nstart:nstop)
        end do
      end do
    end if
  end subroutine run_smooth

  ! --- FACIES: Klasifikasi Jarak Komposisi ---
  character(len=1) function get_facies(ii, jj)
    integer, intent(in) :: ii, jj
    real(dp) :: total_t, big, dist
    integer  :: nn, ll, nhold

    total_t = sum(temp(ii, jj, 1:nfract))
    if (total_t <= 0.001_dp) then
      get_facies = ' '
      return
    end if
    big   = 0.0_dp
    nhold = 1
    do nn = 1, nstand
      dist = 0.0_dp
      do ll = 1, nfract
        dist = dist + (temp(ii, jj, ll) / total_t - stndrd(nn, ll))**2
      end do
      dist = 1.0_dp - sqrt(dist / real(nfract, dp))
      if (dist >= big) then
        big   = dist
        nhold = nn
      end if
    end do
    get_facies = facsym(nhold)
  end function get_facies

  ! --- MAPS: Peta Ketebalan, Fasies, dan Kedalaman (ASCII) ---
  subroutine print_maps(nt_loc)
    integer, intent(in) :: nt_loc
    integer :: ll, ii, jj, row_vals(25), u_i, iu_loc
    character(len=1) :: frow(25)

    do u_i = 1, n_out
      iu_loc = out_units(u_i)

      ! Peta Ketebalan per Fraksi (MTRS x 10)
      do ll = 1, nfract
        write(iu_loc,'(/,A,I2,A,F5.2,A,I3)') ' THICKNESS MAP (MTRS x 10) - FRACTION ', ll, &
                                             ' (', diam(ll), ' MM) | INC ', nt_loc
        write(iu_loc,'(4X,16I4)') (jj, jj=1,ncols)
        do ii = 1, nrows
          do jj = 1, ncols
            row_vals(jj) = int(temp(ii, jj, ll) * 10.0_dp + 0.5_dp)
          end do
          write(iu_loc,'(I3,1X,16I4)') ii, (row_vals(jj), jj=1,ncols)
        end do
      end do

      ! Peta Fasies
      write(iu_loc,'(/,A,I3)') ' FACIES MAP | INC ', nt_loc
      write(iu_loc,'(A)')      ' LEGEND: $ = V.COARSE   * = COARSE   + = MEDIUM   - = FINE   = = V.FINE'
      write(iu_loc,'(4X,16I4)') (jj, jj=1,ncols)
      do ii = 1, nrows
        do jj = 1, ncols
          frow(jj) = get_facies(ii, jj)
        end do
        write(iu_loc,'(I3,1X,16(3X,A1))') ii, (frow(jj), jj=1,ncols)
      end do

      ! Peta Kedalaman Air
      write(iu_loc,'(/,A,I3)') ' DEPTH MAP (' // trim(units) // ') | INC ', nt_loc
      write(iu_loc,'(4X,16I4)') (jj, jj=1,ncols)
      do ii = 1, nrows
        do jj = 1, ncols
          row_vals(jj) = int(depth(ii, jj) + 0.5_dp)
        end do
        write(iu_loc,'(I3,1X,16I4)') ii, (row_vals(jj), jj=1,ncols)
      end do
    end do
  end subroutine print_maps

  real(dp) function erf_f90(x)
    real(dp), intent(in) :: x
    real(dp) :: t, ans, ax
    real(dp), parameter :: p = 0.3275911_dp, a1 = 0.254829592_dp, &
                           a2 = -0.284496736_dp, a3 = 1.421413741_dp, &
                           a4 = -1.453152027_dp, a5 = 1.061405429_dp
    ax = abs(x)
    t  = 1.0_dp / (1.0_dp + p * ax)
    ans = 1.0_dp - (((((a5*t + a4)*t) + a3)*t + a2)*t + a1)*t * exp(-ax*ax)
    if (x < 0.0_dp) then
      erf_f90 = -ans
    else
      erf_f90 = ans
    end if
  end function erf_f90

end program Percobaan1