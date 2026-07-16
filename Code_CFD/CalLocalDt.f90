

    !计算当地时间步长DDSJBC和面上对流项和粘性项的最大特征值和ZDTZZH_MX
    !时间步长的定义参考J.Blazek "Computational Fluid Dynamics:Principles and Applications(Second Edition)" P.191
    subroutine CalLocalDt_original()
    use MODULE_CFD
    implicit none
    real*8 cshu,Vn,cc,Mr2,dS,deltS,tj,Tf,CMu,TMu,zdtzz_nxx,Tm   !定义变量
    real*8 vctr(2:4),VgrdF(2:4),Qf(5)
    integer nf,m,n,j,nd,kj
    
    if((YFPZCG > 1) .and. (YFGSLX > 0)) then  !粘性最大特征值的系数
        cshu = 2.
    elseif(YFGSLX > 0) then
        cshu = 2.
    else
        cshu = 4.
    endif
    cshu = cshu*(dmax1(dble(4)/3.,GAMMA_NS))/LNS
    
    !$OMP PARALLEL PRIVATE(m,n,Vn,cc,Mr2,dS,deltS,tj,Tf,CMu,TMu,zdtzz_nxx,Tm,Qf,VgrdF,vctr) NUM_THREADS(JCZS)
    
    !计算面上的对流项和粘性项最大特征值之和ZDTZZH_MX
    !$OMP DO
    do nf = MZS(WGTSDQ-1)+1,MZS(WGTSDQ)
        m = MLJWG(1,nf); n = MLJWG(2,nf); if((m==0) .or. (n == 0)) cycle 
        if(n < 0) then
            if(SFKY_WG(m) /= 0) cycle
        else
            if((SFKY_WG(m) /= 0) .and. (SFKY_WG(n) /= 0)) cycle
        endif
    
        VgrdF(:) = 0.
        call RECONSTRFACPARA(nf,Qf)    !计算面心参数
        if(SSJBS > DCDDCS) call Vgrdf_Node(nf,VgrdF)
    
        !计算对流项的最大特征值
        Vn = (Qf(2:4)-VgrdF(:)) .sldj. FXSL_MX(:,nf)
        cc = dsqrt(GAMMA_NS*Qf(5)/Qf(1))
        dS = .slqm. FXSL_MX(:,nf)
        if(SFYCL == 0) then    !如果没有预处理
            ZDTZZH_MX(nf) = dabs(Vn)+cc*dS
        else
            Mr2 = dmin1(dble(1), dmax1((.yspfh. Qf(2:4))/cc/cc, 3.*LLMHS*LLMHS, dble(0.001)))
            ZDTZZH_MX(nf) = ((Mr2+1)*(dabs(Vn))+dsqrt(Vn*Vn*(Mr2-1)*(Mr2-1)+4*Mr2*cc*cc*dS*dS))/2
        endif
    
        !计算粘性项的最大特征值,采用Wang的定义
        if(NXJSLX > 0) then
            deltS = dabs(FXSL_MX(2,nf))+dabs(FXSL_MX(3,nf))
            deltS = deltS+dabs(FXSL_MX(4,nf))
            deltS = deltS/2.
            tj = WGTJ(m); if(n > 0) tj = (tj+WGTJ(n))/2.    !网格体积
    
            Tf = GAMMA_NS*Qf(5)/Qf(1)
            CMu = (Tf**1.5)*(LLWD+110)/(Tf*LLWD+110)  
    
            !计算面心上的湍流黏性TMu，取均值
            if(NXJSLX >= 20)  then
                if(n < 0) then
                    TMu = TLNX(m)   !湍流粘性系数
                else
                    if((SFKY_WG(m) == 0) .and. (SFKY_WG(n) == 0)) then
                        TMu = (TLNX(m)+TLNX(n))/2.
                    elseif(SFKY_WG(n) == 0) then
                        TMu = TLNX(n)
                    else
                        TMu = TLNX(m)
                    endif
                endif
            else
                TMu = 0.
            endif
    
            zdtzz_nxx = (CMu/CLPRANDTL+TMu/TLPRANDTL)/Qf(1)     !最大特征值
            ZDTZZH_MX(nf) = ZDTZZH_MX(nf)+cshu*zdtzz_nxx*deltS*deltS/tj
        endif
    enddo
    !$OMP END DO
    
    !定义时间步长(实际上得到的是Vol/dtau)
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle
    
        zdtzz_nxx = 0.  !赋初值
        if(NXJSLX > 0) then
            Tm = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
            CMu = (Tm**1.5)*(LLWD+110)/(Tm*LLWD+110)  
            TMu = 0.
            
            if(NXJSLX >= 20) TMu = TLNX(m)
    
            zdtzz_nxx = cshu*(CMu/CLPRANDTL+TMu/TLPRANDTL)/YSBL(1,m)/WGTJ(m)     !最大特征值
        endif
    
        !计算projections of the control volume on planes(xy,xz,yz.etc)
        vctr(:) = 0.
        cc = dsqrt(GAMMA_NS*YSBL(5,m)/YSBL(1,m))    !音速
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j)
    
            do kj = 2,4
                vctr(kj) = vctr(kj)+dabs(FXSL_MX(kj,nf))    !面法向矢量求和
            enddo
        enddo
        vctr(:) = vctr(:)/2.
    
        DDSJBC(m) = 0.
        if(SFYCL == 0) then
            do kj = 2,4
                DDSJBC(m) = DDSJBC(m)+((dabs(YSBL(kj,m))+cc)+zdtzz_nxx*vctr(kj))*vctr(kj)   !当地时间步长
            enddo
        else
            Mr2 = dmin1(dble(1), dmax1((.yspfh. YSBL(2:,m))/cc/cc, 3.*LLMHS*LLMHS, dble(0.001)))
            do kj = 2,4
                Vn = ((Mr2+1)*(dabs(YSBL(kj,m)))+dsqrt(YSBL(kj,m)*YSBL(kj,m)*(Mr2-1)*(Mr2-1)+4*Mr2*cc*cc))/2
                DDSJBC(m) = DDSJBC(m)+(Vn+zdtzz_nxx*vctr(kj))*vctr(kj)   !当地时间步长
            enddo
        endif
    
        DDSJBC(m) = DDSJBC(m)/CFL_NS      !注意湍流模型的时间步长
        
        !添加实时间步长
        if(SSJBS > DCDDCS) DDSJBC(m) = DDSJBC(m)+1.50*WGTJ(m)/DTREAL
    enddo
    !$OMP END DO
    !$OMP END PARALLEL
    end subroutine CalLocalDt_original

    
    !With Limited CFL
    subroutine CalLocalDt()
    use MODULE_CFD
    implicit none
    real*8 cshu,Vn,cc,Mr2,dS,deltS,tj,Tf,CMu,TMu,zdtzz_nxx,Tm   !定义变量
    real*8 vctr(2:4),VgrdF(2:4),Qf(5)
    integer nf,m,n,j,nd,kj,L,iflimit
    real*8 dQ(5),dQ_ref(5),W(5),F(5),Vel2,LAMDA,SLTS
    real*8 Vis_Stress,tau(2,3),MU,T,UVW_XYZ(1:3,1:3)
    real*8 roui,ggm1,QDeriv(2:4,5),TDeriv(2:4)

    real*8,parameter:: P_ratio   = 0.1d0
    real*8,parameter:: uvw_ratio = 2.0d0
    real*8,parameter:: T_ratio   = 0.1d0

    if((YFPZCG > 1) .and. (YFGSLX > 0)) then  !粘性最大特征值的系数
        cshu = 2.
    elseif(YFGSLX > 0) then
        cshu = 2.
    else
        cshu = 4.
    endif
    cshu = cshu*(dmax1(dble(4)/3.,GAMMA_NS))/LNS

    !$OMP PARALLEL PRIVATE(m,n,Vn,cc,Mr2,dS,deltS,tj,Tf,CMu,TMu,   &
    !$OMP             zdtzz_nxx,Tm,Qf,VgrdF,vctr,iflimit,L,dQ,   &
    !$OMP             dQ_ref,W,F,Vel2,LAMDA,SLTS,Vis_Stress,tau,MU,   &
    !$OMP             T,UVW_XYZ,roui,ggm1,QDeriv,TDeriv) NUM_THREADS(JCZS)

    !计算面上的对流项和粘性项最大特征值之和ZDTZZH_MX
    !$OMP DO
    do nf = MZS(WGTSDQ-1)+1,MZS(WGTSDQ)
        m = MLJWG(1,nf); n = MLJWG(2,nf); if((m==0) .or. (n == 0)) cycle 
        if(n < 0) then
            if(SFKY_WG(m) /= 0) cycle
        else
            if((SFKY_WG(m) /= 0) .and. (SFKY_WG(n) /= 0)) cycle
        endif

        VgrdF(:) = 0.
        call RECONSTRFACPARA(nf,Qf)    !计算面心参数
        if(SSJBS > DCDDCS) call Vgrdf_Node(nf,VgrdF)

        !计算对流项的最大特征值
        Vn = (Qf(2:4)-VgrdF(:)) .sldj. FXSL_MX(:,nf)
        cc = dsqrt(GAMMA_NS*Qf(5)/Qf(1))
        dS = .slqm. FXSL_MX(:,nf)
        if(SFYCL == 0) then    !如果没有预处理
            ZDTZZH_MX(nf) = dabs(Vn)+cc*dS
        else
            Mr2 = dmin1(dble(1), dmax1((.yspfh. Qf(2:4))/cc/cc, 3.*LLMHS*LLMHS, dble(0.001)))
            ZDTZZH_MX(nf) = ((Mr2+1)*(dabs(Vn))+dsqrt(Vn*Vn*(Mr2-1)*(Mr2-1)+4*Mr2*cc*cc*dS*dS))/2
        endif

        !计算粘性项的最大特征值,采用Wang的定义
        if(NXJSLX > 0) then
            deltS = dabs(FXSL_MX(2,nf))+dabs(FXSL_MX(3,nf))
            deltS = deltS+dabs(FXSL_MX(4,nf))
            deltS = deltS/2.
            
            !网格体积
            tj = WGTJ(m)
            if(n > 0) tj = (tj+WGTJ(n))/2. 

            Tf = GAMMA_NS*Qf(5)/Qf(1)
            CMu = (Tf**1.5)*(LLWD+110)/(Tf*LLWD+110)  

            !计算面心上的湍流黏性TMu，取均值
            if(NXJSLX >= 20)  then
                if(n < 0) then
                    TMu = TLNX(m)   !湍流粘性系数
                else
                    if((SFKY_WG(m) == 0) .and. (SFKY_WG(n) == 0)) then
                        TMu = (TLNX(m)+TLNX(n))/2.
                    elseif(SFKY_WG(n) == 0) then
                        TMu = TLNX(n)
                    else
                        TMu = TLNX(m)
                    endif
                endif
            else
                TMu = 0.
            endif

            zdtzz_nxx = (CMu/CLPRANDTL+TMu/TLPRANDTL)/Qf(1)     !最大特征值
            ZDTZZH_MX(nf) = ZDTZZH_MX(nf)+cshu*zdtzz_nxx*deltS*deltS/tj
        endif
    enddo
    !$OMP END DO

    !定义时间步长(实际上得到的是Vol/dtau)
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        zdtzz_nxx = 0.  !赋初值
        if(NXJSLX > 0) then
            Tm = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
            CMu = (Tm**1.5)*(LLWD+110)/(Tm*LLWD+110)  
            TMu = 0.; if(NXJSLX >= 20) TMu = TLNX(m)

            zdtzz_nxx = cshu*(CMu/CLPRANDTL+TMu/TLPRANDTL)/YSBL(1,m)/WGTJ(m)     !最大特征值
        endif

        !计算projections of the control volume on planes(xy,xz,yz.etc)
        vctr(:) = 0.
        cc = dsqrt(GAMMA_NS*YSBL(5,m)/YSBL(1,m))    !音速
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j)

            do kj = 2,4
                vctr(kj) = vctr(kj)+dabs(FXSL_MX(kj,nf))    !面法向矢量求和
            enddo
        enddo
        vctr(:) = vctr(:)/2.
        
        !DDSJBC
        DDSJBC(m) = 0.
        if(SFYCL == 0) then
            do kj = 2,4
                DDSJBC(m) = DDSJBC(m)+((dabs(YSBL(kj,m))+cc)+zdtzz_nxx*vctr(kj))*vctr(kj)   !当地时间步长
            enddo
        else
            Mr2 = dmin1(dble(1), dmax1((.yspfh. YSBL(2:,m))/cc/cc, 3.*LLMHS*LLMHS, dble(0.001)))
            do kj = 2,4
                Vn = ((Mr2+1)*(dabs(YSBL(kj,m)))+dsqrt(YSBL(kj,m)*YSBL(kj,m)*(Mr2-1)*(Mr2-1)+4*Mr2*cc*cc))/2
                DDSJBC(m) = DDSJBC(m)+(Vn+zdtzz_nxx*vctr(kj))*vctr(kj)   !当地时间步长
            enddo
        endif

        F(1:5) = CZ_NS(:,m) / WGTJ(m)
        W(1:5) = YSBL(:,m)
        W(5) = W(5) * GAMMA_NS / W(1)

        roui = 1.d0/W(1)
        ggm1 = GAMMA_NS*(GAMMA_NS-1.d0)

        dQ(1) = F(1)
        dQ(2) = -W(2)*roui*F(1) + roui*F(2)
        dQ(3) = -W(3)*roui*F(1) + roui*F(3)
        dQ(4) = -W(4)*roui*F(1) + roui*F(4)
        dQ(5) = (ggm1*roui*0.5d0*(W(2)*W(2)+W(3)*W(3)+W(4)*W(4))-W(5)*roui)*F(1) &
        - ggm1*W(2)*roui*F(2) - ggm1*W(3)*roui*F(3) - ggm1*W(4)*roui*F(4) + ggm1*roui*F(5)

        dQ(1)  = ( dQ(1)*W(5) + dQ(5)*W(1) )/GAMMA_NS
        Vel2   = W(2)*W(2) + W(3)*W(3) + W(4)*W(4)

        if(NXJSLX == 0) then
            dQ_ref(1) = P_ratio*max(0.5d0*W(1)*Vel2,W(1)*W(5)/GAMMA_NS,(1E-9)/GAMMA_NS)
        else
            call Gradient_GG(m,QDeriv,TDeriv)
            do kj = 2,4
                UVW_XYZ(1:3,kj-1) = QDeriv(kj,2:4)
            enddo
            T   = W(5)
            CMu = (Tf**1.5)*(LLWD+110)/(Tf*LLWD+110)
            TMu = 0.; if(NXJSLX >= 20) TMu = TLNX(m)
            MU = CMU + TMU

            tau(1,1) = MU * ( 2.d0*UVW_XYZ(1,1) - ( UVW_XYZ(2,2) + UVW_XYZ(3,3) ) ) * (2.d0 / 3.d0)
            tau(1,2) = MU * ( 2.d0*UVW_XYZ(2,2) - ( UVW_XYZ(1,1) + UVW_XYZ(3,3) ) ) * (2.d0 / 3.d0)
            tau(1,3) = MU * ( 2.d0*UVW_XYZ(3,3) - ( UVW_XYZ(1,1) + UVW_XYZ(2,2) ) ) * (2.d0 / 3.d0)
            tau(2,1) = MU * ( UVW_XYZ(1,2) + UVW_XYZ(2,1) )
            tau(2,2) = MU * ( UVW_XYZ(3,1) + UVW_XYZ(1,3) )
            tau(2,3) = MU * ( UVW_XYZ(2,3) + UVW_XYZ(3,2) )

            Vis_Stress = max(abs(tau(1,1)),abs(tau(1,2)),abs(tau(1,3)),abs(tau(2,1)),abs(tau(2,2)),abs(tau(2,3)))
            dQ_ref(1) = P_ratio*max(0.5d0*W(1)*Vel2,Vis_Stress,W(1)*W(5)/GAMMA_NS,(1E-9)/GAMMA_NS)
        endif

        dQ_ref(2:4) = uvw_ratio*max(sqrt(Vel2),LLMHS * (1E-9))
        dQ_ref(5)   = T_ratio*W(5)

        LAMDA = DDSJBC(m) / WGTJ(m)

        SLTS = 1.d0
        iflimit = 0
        do L = 1,5
            dQ(L) = abs(dQ(L)) / LAMDA

            if(dQ(L) > dQ_ref(L)) then
                SLTS = min(max(dQ_ref(L)/dQ(L),0.d0),1.d0,SLTS)
                iflimit = 1
            endif
        enddo
            
        if(iflimit /= 0) then
            iLimit_CFL = iLimit_CFL + 1
        endif

        DDSJBC(m) = DDSJBC(m)/ (CFL_NS * SLTS)      !注意湍流模型的时间步长

        !添加实时间步长
        if(SSJBS > DCDDCS) DDSJBC(m) = DDSJBC(m)+1.50*WGTJ(m)/DTREAL
    enddo
    !$OMP END DO
    !$OMP END PARALLEL
    end subroutine CalLocalDt
