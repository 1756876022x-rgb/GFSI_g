

!求解湍流模型
subroutine TMSolver()
    use MODULE_CFD
    implicit none
    real*8 Qf(5),VDeriv(2:4,2:4)   !定义变量，VDeriv(:,i)表示变量i的空间导数,2-4为u-v-w
    real*8 vort,strain
    integer j,m,nf

    !$OMP PARALLEL NUM_THREADS(JCZS)
    !改时间步长为湍流
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        DDSJBC(m) = DDSJBC(m)*CFL_TL
    enddo
    !$OMP END DO

    !计算涡强度、应变率
    !$OMP DO PRIVATE(vort,strain)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        call VortStrain(m,vort,strain)

        WQD(m) = vort
        if(((NXJSLX > 21) .and. (NXJSLX /= 30) .and. (NXJSLX /= 31)) .or. (ZLMX_TL > 0)) YBLM(m) = strain    !SA的DDES; SST的DES和DDES; 转捩模型
        if(NXJSLX < 30) WQD(m) = vort+2.*(dmin1(0.,strain-vort))    !对SA模型进行修正
    enddo
    !$OMP END DO
    !$OMP END PARALLEL

    !转捩模型求解出的参数会在之后的KW中用到
    if(ZLMX_TL > 0) call TransitionMain()  !先求解转捩模型

    !求解湍流模型方程
    if((NXJSLX >= 20) .and. (NXJSLX < 30)) call SASolver()  !求解SA湍流模型方程
    if((NXJSLX >= 30) .and. (NXJSLX < 40)) call KWSolver() !求解K-W湍流模型方程

    !计算湍流粘性和改时间步长为NS
    !$OMP PARALLEL DO NUM_THREADS(JCZS)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        DDSJBC(m) = DDSJBC(m)/CFL_TL
    enddo
    !$OMP END PARALLEL DO
end subroutine TMSolver

