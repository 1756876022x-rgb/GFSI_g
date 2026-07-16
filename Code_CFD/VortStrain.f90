

!计算涡强度、应变率
subroutine VortStrain(m,vort,strain)
    use MODULE_CFD
    implicit none
    integer, intent(in):: m     !定义变量
    real*8 vort,strain,VDeriv(2:4,2:4),Qf(5)
    real*8 Tm,CMu,rd
    integer j,nf

    VDeriv(:,:) = 0.
    if(YFPZCG >= 3) then   !2011.12.20 如果已得到格心梯度
        VDeriv(:,:) = QTIDU(:,2:4,m)

    else
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j)
            call RECONSTRFACPARA(nf,Qf)  !计算面心参数

            if(m == MLJWG(1,nf)) then
                VDeriv(:,2) = VDeriv(:,2)+Qf(2)*FXSL_MX(:,nf)   !求和
                VDeriv(:,3) = VDeriv(:,3)+Qf(3)*FXSL_MX(:,nf)
                VDeriv(:,4) = VDeriv(:,4)+Qf(4)*FXSL_MX(:,nf)
            else
                VDeriv(:,2) = VDeriv(:,2)-Qf(2)*FXSL_MX(:,nf)   !求和
                VDeriv(:,3) = VDeriv(:,3)-Qf(3)*FXSL_MX(:,nf)
                VDeriv(:,4) = VDeriv(:,4)-Qf(4)*FXSL_MX(:,nf)
            endif
        enddo
        VDeriv(:,:) = VDeriv(:,:)/WGTJ(m)   !得到梯度
    endif

    !涡强度
    vort = (VDeriv(3,2)-VDeriv(2,3))**2+(VDeriv(4,2)-VDeriv(2,4))**2+(VDeriv(4,3)-VDeriv(3,4))**2
    vort = dsqrt(vort)

    !应变率
    strain = VDeriv(2,2)*VDeriv(2,2)+VDeriv(3,3)*VDeriv(3,3)+VDeriv(4,4)*VDeriv(4,4)
    strain = strain*2.+(VDeriv(3,2)+VDeriv(2,3))**2+(VDeriv(4,2)+VDeriv(2,4))**2+(VDeriv(4,3)+VDeriv(3,4))**2
    strain = dsqrt(strain)
end subroutine VortStrain
