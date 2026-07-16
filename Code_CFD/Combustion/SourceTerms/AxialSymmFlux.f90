
    ! 轴对称情况下的特殊计算
    ! 只承认z=0的对称轴！！！
    subroutine AxialSymmFlux_CBT(m,flux_NS,flux_CBT)
    use MODULE_CFD
    use Module_CBT
    use Module_Cmp
    implicit none
    integer m,k,i,j,kj
    real*8 flux_NS(5),flux_CBT(ZFGS),Rhoh,Tmp_T,Tmp_H,Rho_H,RhoR
    real*8 flux_NS_Vis(5),flux_NS_CBT_Vis(ZFGS)          !用于暂时存储粘性通量
    real*8 QDeriv(2:4,5),TDeriv(2:4),SDeriv(2:4,ZFGS),ZLFSDeriv(2:4,ZFGS)  !格心导数
    real*8 Q(5+ZFGS)
    real*8 Tmu,CMu,Ck,TLMu,TLMu2
    real*8 D(ZFGS)                !扩散系数
    real*8 Txz,Tzz,Qz,T_theta
    real*8 h(ZFGS)
    real*8 RhoDh(2:4)

    !计算无粘通量*****************************************************
    RhoR =  Vecdot(ZFBL(:,m),QTCS(:),ZFGS)
    Tmp_T = YSBL(5,m)/RhoR

    RhoH = 0.d0
    do k = 1,ZFGS
        call Enthalpy_calc(k,Tmp_T,Tmp_H)
        RhoH = RhoH + ZFBL(k,m)*Tmp_H
    end do
    RhOH = RhoH + 0.5d0*YSBL(1,m)*(.yspfh. YSBL(2:4,m))

    flux_NS(1) = YSBL(1,m)*YSBL(4,m)
    flux_NS(2) = YSBL(1,m)*YSBL(2,m)*YSBL(4,m)
    flux_NS(3) = 0.D0
    flux_NS(4) = YSBL(1,m)*YSBL(4,m)*YSBL(4,m)
    flux_NS(5) = RhoH*YSBL(4,m)

    flux_NS(1:5) = -flux_NS(1:5)*WGTJ(m)/ZB_GX(4,m)

    do k = 1,ZFGS
        flux_CBT(k) = ZFBL(k,m)*YSBL(4,m)
    end do

    flux_CBT(1:ZFGS) = -flux_CBT(1:ZFGS)*WGTJ(m)/ZB_GX(4,m)

    !计算粘性通量*****************************************************
    if(NXJSLX>0)then
        !计算体网格的空间导数
        QDeriv(:,:)=0.d0
        TDeriv(:)=0.d0
        SDeriv(:,:)=0.d0
        ZLFSDeriv(:,:)=0.d0
        call Gradient_GG_CBT(m,QDeriv,TDeriv,SDeriv,ZLFSDeriv)
    

        !计算粘性系数和热传导系数
        Q(1:5)=YSBL(1:5,m)
        Q(6:5+ZFGS)=ZFBL(1:ZFGS,m)
        !计算温度
        Tmp_T = Q(5)/RhoR
        
        
        !计算层流粘性系数和热传导系数
        call Viscosity_parameter_CBT(Q,Tmp_T*LLWD,CMu,Ck)
        !无量纲化
        CMu=CMu/LLNXXS
        Ck=Ck/( TzGamma*CKQTCS*LLNXXS )

        
        !CMu = (Tmp_T**1.5)*(LLWD+110)/(Tmp_T*LLWD+110)
        !Ck= CMu/CLPRANDTL/(GAMMA_NS-1.)

        if(NXJSLX >= 20) then   
            !计算湍流粘性系数

            !m = MLJWG(1,nf); n = MLJWG(2,nf)
            !TMu = TLNX(m)
            !if(n > 0) then  !有邻居
            !    if(SFKY_WG(n) == 0) TMu = (TLNX(m)+TLNX(n))/2.
            !endif
            !TLMu = CMu+TMu
            !TLMu2 = (CMu/CLPRANDTL+TMu/TLPRANDTL)/(GAMMA_NS-1.)
            write(*,*)"do not have turbulent flow slover!! Please chech your parameters"
            stop
        else
            TLMu=CMu
            TLMu2=Ck
        endif

        !计算组分方程扩散系数
        call Cal_ZF_tranportation(Q,D,CMu,TMu)
        !D(:)=0.d0

        !计算切应力
        Tzz = TLMu*(-2.*QDeriv(2,2)+4.*QDeriv(4,4)-2.d0*YSBL(4,m)/ZB_GX(4,m))/3.
        Txz = TLMu*(QDeriv(4,2)+QDeriv(2,4))
        T_theta=-2.d0/3.d0*TLMu*(QDeriv(2,2)+QDeriv(4,4)+YSBL(4,m)/ZB_GX(4,m))+2*TLMu*YSBL(4,m)/ZB_GX(4,m)
        
        
        !计算RhoDh
        do i=1,ZFGS
            call Enthalpy_calc(i,Tmp_T,h(i))
        enddo
        do i=2,4
            RhoDh(i)=0.d0
            do j=1,ZFGS
                RhoDh(i) = RhoDh(i) + Q(1)*D(j)*ZLFSDeriv(i,j)*h(j)
            enddo
        enddo

        !热通量 
        Qz = TLMu2*TDeriv(4)+RhoDh(4)

        !计算粘性通量
        flux_NS_Vis(1)=0.d0
        flux_NS_Vis(2)=Txz
        flux_NS_Vis(3)=0.d0
        flux_NS_Vis(4)=Tzz-T_theta
        flux_NS_Vis(5)=YSBL(2,m)*Txz+YSBL(4,m)*Tzz+Qz
        flux_NS_CBT_Vis(1:ZFGS)=Q(1)*D(1:ZFGS)*ZLFSDeriv(4,1:ZFGS)

        flux_NS_Vis(1:5) = -flux_NS_Vis(1:5)*WGTJ(m)/ZB_GX(4,m)
        flux_NS_CBT_Vis(1:ZFGS)=-flux_NS_CBT_Vis(1:ZFGS)*WGTJ(m)/ZB_GX(4,m)

        !合并粘性通量和无粘通量
        flux_NS(1:5)=flux_NS(1:5)-flux_NS_Vis(1:5)/LNS
        flux_CBT(1:ZFGS) = flux_CBT(1:ZFGS)-flux_NS_CBT_Vis(1:ZFGS)/LNS

    endif

    end subroutine

    
    ! 轴对称情况下的特殊计算
    ! 只承认z=0的对称轴！！！
    subroutine AxialSymmFlux(m,flux_NS)
    use MODULE_CFD
    implicit none
    integer m,k
    real*8 flux_NS(5),Rhoh,Tmp_H,Rho_H,RhoR
    real*8 flux_NS_Vis(5)
    real*8 Tmu,CMu,Ck,TLMu,TLMu2
    real*8 Txz,Tzz,Qz,T_theta
    real*8 QDeriv(2:4,5),TDeriv(2:4)
    real*8 Tf
    
    RhoH = GAMMA_NS*YSBL(5,m)/(GAMMA_NS-1.D0) + 0.5d0*YSBL(1,m)*(.yspfh. YSBL(2:4,m))
    flux_NS(1) = YSBL(1,m)*YSBL(4,m)
    flux_NS(2) = YSBL(1,m)*YSBL(2,m)*YSBL(4,m)
    flux_NS(3) = 0.D0
    flux_NS(4) = YSBL(1,m)*YSBL(4,m)*YSBL(4,m)
    flux_NS(5) = RhoH*YSBL(4,m)

    flux_NS(1:5) = -flux_NS(1:5)*WGTJ(m)/ZB_GX(4,m)
    

    !计算粘性通量*****************************************************
    if(NXJSLX>0)then
        !计算体网格的空间导数
        call Gradient_GG(m,QDeriv,TDeriv)
        

        Tf = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
        CMu = (Tf**1.5)*(LLWD+110)/(Tf*LLWD+110)

        !如果是湍流计算
        if(NXJSLX >= 20) then   
            TMu = TLNX(m)
            TLMu = CMu+TMu
            TLMu2 = (CMu/CLPRANDTL+TMu/TLPRANDTL)/(GAMMA_NS-1.)
        else
            TLMu = CMu
            TLMu2 = CMu/CLPRANDTL/(GAMMA_NS-1.)
        endif

        !计算切应力
        Tzz = TLMu*(-2.*QDeriv(2,2)+4.*QDeriv(4,4)-2.d0*YSBL(4,m)/ZB_GX(4,m))/3.
        Txz = TLMu*(QDeriv(4,2)+QDeriv(2,4))
        T_theta=-2.d0/3.d0*TLMu*(QDeriv(2,2)+QDeriv(4,4)+YSBL(4,m)/ZB_GX(4,m))+2*TLMu*YSBL(4,m)/ZB_GX(4,m)

        !热通量 
        Qz = TLMu2 * TDeriv(4)

        !计算粘性通量
        flux_NS_Vis(1)=0.d0
        flux_NS_Vis(2)=Txz
        flux_NS_Vis(3)=0.d0
        flux_NS_Vis(4)=Tzz-T_theta
        flux_NS_Vis(5)=YSBL(2,m)*Txz+YSBL(4,m)*Tzz+qz
        
        flux_NS_Vis(1:5) = -flux_NS_Vis(1:5)*WGTJ(m)/ZB_GX(4,m)
            
        !合并粘性通量和无粘通量
        flux_NS(1:5)=flux_NS(1:5)-flux_NS_Vis(1:5)/LNS

    endif

    end subroutine

    
    
    ! 轴对称情况下的特殊计算
    ! 只承认y=0的对称轴！！！
    subroutine AxialSymmFlux_Y(m,flux_NS)
    use MODULE_CFD
    implicit none
    integer m,k
    real*8 flux_NS(5),Rhoh,Tmp_H,Rho_H,RhoR
    real*8 flux_NS_Vis(5)
    real*8 Tmu,CMu,Ck,TLMu,TLMu2
    real*8 Txy,Tyy,Qy,T_theta
    real*8 QDeriv(2:4,5),TDeriv(2:4)
    real*8 Tf
    
    RhoH = GAMMA_NS*YSBL(5,m)/(GAMMA_NS-1.D0) + 0.5d0*YSBL(1,m)*(.yspfh. YSBL(2:4,m))
    flux_NS(1) = YSBL(1,m)*YSBL(3,m)
    flux_NS(2) = YSBL(1,m)*YSBL(2,m)*YSBL(3,m)
    flux_NS(3) = YSBL(1,m)*YSBL(3,m)*YSBL(3,m)
    flux_NS(4) = 0.d0
    flux_NS(5) = RhoH*YSBL(3,m)

    flux_NS(1:5) = -flux_NS(1:5)*WGTJ(m)/ZB_GX(3,m)
    

    !计算粘性通量*****************************************************
    if(NXJSLX>0)then
        !计算体网格的空间导数
        call Gradient_GG(m,QDeriv,TDeriv)
        
        Tf = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
        CMu = (Tf**1.5)*(LLWD+110)/(Tf*LLWD+110)

        !如果是湍流计算
        if(NXJSLX >= 20) then   
            TMu = TLNX(m)
            TLMu = CMu+TMu
            TLMu2 = (CMu/CLPRANDTL+TMu/TLPRANDTL)/(GAMMA_NS-1.)
        else
            TLMu = CMu
            TLMu2 = CMu/CLPRANDTL/(GAMMA_NS-1.)
        endif

        !计算切应力
        Tyy = TLMu*(-2.*QDeriv(2,2)+4.*QDeriv(3,3)-2.d0*YSBL(3,m)/ZB_GX(3,m))/3.
        Txy = TLMu*(QDeriv(3,2)+QDeriv(2,3))
        T_theta=-2.d0/3.d0*TLMu*(QDeriv(2,2)+QDeriv(3,3)+YSBL(3,m)/ZB_GX(3,m))+2*TLMu*YSBL(3,m)/ZB_GX(3,m)

        !热通量 
        Qy = TLMu2*TDeriv(3)

        !计算粘性通量
        flux_NS_Vis(1)=0.d0
        flux_NS_Vis(2)=Txy
        flux_NS_Vis(3)=Tyy-T_theta
        flux_NS_Vis(4)=0.d0
        flux_NS_Vis(5)=YSBL(2,m)*Txy+YSBL(3,m)*Tyy+Qy
        
        flux_NS_Vis(1:5) = -flux_NS_Vis(1:5)*WGTJ(m)/ZB_GX(3,m)
            
        !合并粘性通量和无粘通量
        flux_NS(1:5)=flux_NS(1:5)-flux_NS_Vis(1:5)/LNS

    endif

    end subroutine AxialSymmFlux_Y


 !!采用Green-Gauss法求解格心处的梯度QDeriv,TDeriv(目前只支持面心平均)
 !   !输入为体网格编号m，输出为格心各原始变量梯度 QDeriv(2-4,1-5) 和温度梯度 TDeriv(2-4)
 !   subroutine Gradient_GG_CBT_tmp(m,QDeriv,TDeriv,SDeriv,ZLFSDeriv)
 !   use MODULE_CFD
 !   use Module_CBT
 !   use Module_Cmp
 !   implicit none
 !   integer, intent (in) :: m   !定义变量
 !   real*8 sig,Tf,RhoR
 !   real*8 gxzb(2:4),QDeriv(2:4,5),TDeriv(2:4),SDeriv(2:4,ZFGS),ZLFSDeriv(2:4,ZFGS)   !QDeriv(:,i)表示变量i的空间导数
 !   integer j,kj,kj2,nf
 !   real*8 :: Qf(5+ZFGS),QfZLFS(ZFGS)
 !
 !
 !   QDeriv(:,:) = 0.d0
 !   TDeriv(:)   = 0.d0
 !   SDeriv(:,:) = 0.d0
 !   ZLFSDeriv(:,:) =0.d0    !赋初值
 !   do j = WGSYMXH(m-1)+1,WGSYMXH(m)
 !       nf = WGSYM(j)
 !
 !       if(MLJWG(2,nf) < 0) then
 !           call GhostCell_CBT(nf,gxzb,Qf)    !计算虚网格格心坐标gxzb和流场参数Qgx(此处用Qf代替)
 !           do kj = 1,5
 !               Qf(kj) = (YSBL(kj,m)+Qf(kj))/2.d0
 !           enddo
 !           do kj = 6,ZFGS+5
 !               Qf(kj) = (ZFBL(kj-5,m)+Qf(kj))/2.d0
 !           enddo
 !       else
 !           call RECONSTRFACPARA_CBT(nf,Qf)
 !       endif
 !
 !       
 !       
 !       ! 计算温度
 !       RhoR = Vecdot(Qf(6:5+ZFGS),QTCS(1:ZFGS),ZFGS)
 !       Tf = Qf(5)/RhoR
 !       ! 计算组分质量分数
 !       QfZLFS(1:ZFGS)=Qf(6:5+ZFGS)/Qf(1)
 !
 !       sig = dble(1)
 !       if(m == MLJWG(2,nf)) sig = -sig  !符号变量
 !
 !       do kj = 1,5
 !           do kj2 = 2,4
 !               QDeriv(kj2,kj) = QDeriv(kj2,kj)+sig*Qf(kj)*FXSL_MX(kj2,nf)  !求和
 !           enddo
 !       enddo
 !
 !       do kj2 = 2,4
 !           TDeriv(kj2) = TDeriv(kj2)+sig*Tf*FXSL_MX(kj2,nf)  !求和
 !       enddo
 !
 !       do kj = 6,5+ZFGS
 !           do kj2 = 2,4
 !               SDeriv(kj2,kj-5) = SDeriv(kj2,kj-5)+sig*Qf(kj)*FXSL_MX(kj2,nf)  !求和
 !           enddo
 !       enddo 
 !
 !       do kj= 1,ZFGS
 !           do kj2= 2,4
 !               ZLFSDeriv(kj2,kj) =ZLFSDeriv(kj2,kj)+sig*QfZLFS(kj)*FXSL_MX(kj2,nf)
 !           enddo
 !       enddo
 !
 !   enddo
 !
 !   QDeriv(:,:) = QDeriv(:,:)/WGTJ(m)
 !   TDeriv(:)   = TDeriv(:)/WGTJ(m)
 !   SDeriv(:,:) = SDeriv(:,:)/WGTJ(m)
 !   ZLFSDeriv(:,:) = ZLFSDeriv(:,:)/WGTJ(m)
 !!   
 !   end subroutine 
 !   
    
    !
    !!采用Green-Gauss法求解格心处的梯度QDeriv,TDeriv
    !!输入为体网格编号m，输出为格心各原始变量梯度 QDeriv(2-4,1-5) 和温度梯度 TDeriv(2-4)
    !subroutine Gradient_GG_tmp(m,QDeriv,TDeriv)
    !use MODULE_CFD
    !implicit none
    !integer, intent (in) :: m   !定义变量
    !real*8 sig,Tf
    !real*8 gxzb(2:4),Qf(5),QDeriv(2:4,5),TDeriv(2:4)   !QDeriv(:,i)表示变量i的空间导数
    !integer j,kj,kj2,nf
    !
    !QDeriv(:,:) = 0.; TDeriv(:) = 0.    !赋初值
    !do j = WGSYMXH(m-1)+1,WGSYMXH(m)
    !    nf = WGSYM(j)
    !
    !    if(MLJWG(2,nf) < 0) then
    !        call GhostCell(nf,gxzb,Qf)    !计算虚网格格心坐标gxzb和流场参数Qgx(此处用Qf代替)
    !        do kj = 1,5
    !            Qf(kj) = (YSBL(kj,m)+Qf(kj))/2.
    !        enddo
    !    else
    !        call RECONSTRFACPARA(nf,Qf)
    !    endif
    !
    !    Tf = GAMMA_NS*Qf(5)/Qf(1)
    !
    !    sig = dble(1); if(m == MLJWG(2,nf)) sig = -sig  !符号变量
    !    do kj = 1,5
    !        do kj2 = 2,4
    !            QDeriv(kj2,kj) = QDeriv(kj2,kj)+sig*Qf(kj)*FXSL_MX(kj2,nf)  !求和
    !        enddo
    !    enddo
    !    do kj2 = 2,4
    !        TDeriv(kj2) = TDeriv(kj2)+sig*Tf*FXSL_MX(kj2,nf)  !求和
    !    enddo
    !enddo
    !
    !QDeriv(:,:) = QDeriv(:,:)/WGTJ(m)
    !TDeriv(:) = TDeriv(:)/WGTJ(m)
    !end subroutine Gradient_GG_tmp
    !