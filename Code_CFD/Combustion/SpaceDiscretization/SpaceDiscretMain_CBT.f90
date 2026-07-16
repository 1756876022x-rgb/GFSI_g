

    !空间离散的主程序:求得面上的无粘和粘性通量
    subroutine SpaceDiscretMain_CBT(nf,flux_NS,flux_CBT)
    use MODULE_CFD
    use Module_CBT
    implicit none
    integer, intent (in) :: nf
    real*8 flux_NS(5),flux_CBT(ZFGS)

    !计算对流通量项
    call InviscidFlux_CBT(nf,flux_NS,flux_CBT)

    !计算粘性通量项
    if(NXJSLX > 0) then
        !call ViscousFlux_CBT(nf,flux_NS,flux_CBT)
        call ViscousFlux(nf,flux_NS)
    endif
    
    
    end subroutine 
