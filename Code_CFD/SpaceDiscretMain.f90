

    !空间离散的主程序:求得面上的无粘和粘性通量
    subroutine SpaceDiscretMain(nf,flux)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: nf
    real*8 flux(5)

    !计算对流通量项
    call InviscidFlux(nf,flux)

    !计算粘性通量项
    if(NXJSLX > 0) call ViscousFlux(nf,flux)
    end subroutine SpaceDiscretMain
