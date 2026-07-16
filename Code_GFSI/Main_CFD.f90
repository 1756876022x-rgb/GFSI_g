

!CFD的主程序
subroutine Main_CFD()
    use IFPORT
    use MODULE_GFSI
    implicit none
    integer mf    !定义变量
    character($MAXPATH) dir


    write (*,*)
    write (*,*) '  ***call the CFD Solver.....'

    call InfoTreat_GFSI2CFD

    call UAS3D

    write (*,*) '  ***CFD Solver is finished.'    !输出信息
    write (*,*)
end subroutine Main_CFD
