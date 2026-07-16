    subroutine ShowBanner
    use MODULE_CFD
    implicit none
    integer ierr

    !与GFSI进行数据交流
    !........

    if(SSJBS <= 1) then
        !write(*,*)
        !write(*,*) '  *****************************************************'
        !write(*,*) '  All Rights Reserved by Jiang Y.W. and Pro. Ye Z.Y.'
        !write(*,*) '  Programmed by Jiang YW, Ye`s Team of Northwestern Polytechnical University'
        !write(*,*) '  Email: yuewenj@gmail.com'
        !write(*,*)
        !write(*,*) '  It is used to solve the Navier-Stokes Eq. based on mix-element meshes.'
        !write(*,*) '  It is grid independent. Namely, it can treat arbitary polygon and quality.'
        !write(*,*) '  *****************************************************'
        !write(*,*)

        open(1,file = './Output/CompInfo.dat'); write(1,*); close(1)
    endif

    end subroutine ShowBanner