    ! With Limited CFL
    ! 暂时不考虑粘性对时间步长的影响
    ! 暂时去掉了SLTS
    subroutine CalLocalDt_CBT()
    use MODULE_CFD
    use Module_CBT
    use Module_Cmp
    implicit none
    real*8 cshu,Vn,cc,Mr2,dS,deltS,tj,Tf,CMu,TMu,zdtzz_nxx,Tm   !定义变量
    real*8 vctr(2:4),VgrdF(2:4),Qf(5+ZFGS)
    integer nf,m,n,j,nd,kj,L,iflimit
    real*8 dQ(5+ZFGS),dQ_ref(5),W(5),F(5),Vel2,LAMDA,SLTS
    real*8 Vis_Stress,tau(2,3),MU,T,UVW_XYZ(1:3,1:3)
    real*8 roui,ggm1,QDeriv(2:4,5),TDeriv(2:4)
    real*8 RhoR,RhoCp,Tmp_T,Gamma,Tmp_Cp
    real*8 Ck

    real*8,parameter:: P_ratio   = 0.1d0
    real*8,parameter:: uvw_ratio = 2.0d0
    real*8,parameter:: T_ratio   = 0.1d0


    !$OMP PARALLEL PRIVATE(m,n,Vn,RhoR,Tmp_T,Tmp_Cp,RhoCp,Gamma,   &
    !$OMP             cc,Mr2,dS,deltS,tj,Tf,CMu,TMu,   &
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

        call RECONSTRFACPARA_CBT(nf,Qf)    !计算面心参数
        if(SSJBS > DCDDCS) call Vgrdf_Node(nf,VgrdF)

        !计算对流项的最大特征值
        Vn = (Qf(2:4)-VgrdF(:)) .sldj. FXSL_MX(:,nf)
        ! 计算Gamma
        RhoR = Vecdot(Qf(6:5+ZFGS),QTCS(1:ZFGS),ZFGS)
        Tmp_T = Qf(5)/RhoR
        RhoCp = 0.d0
        do kj = 1,ZFGS
            call Cp_calc(kj,Tmp_T,Tmp_Cp)
            RhoCp = RhoCp + Qf(5+kj)*Tmp_Cp
        enddo
        Gamma = RhoCp/(RhoCp-RhoR)
        
        !zcx for debug
        if(Qf(5)<0.or.Qf(1)<0) then
            cc=1.d-5
        else
            cc = dsqrt(Gamma*Qf(5)/(Qf(1))) ! 音速SOS
        endif

        dS = .slqm. FXSL_MX(:,nf)
        
        if(SFYCL == 0) then    !如果没有预处理
            ZDTZZH_MX(nf) = dabs(Vn)+cc*dS
        else
            Mr2 = dmin1(dble(1), dmax1((.yspfh. Qf(2:4))/cc/cc, 3.*LLMHS*LLMHS, dble(0.001)))
            ZDTZZH_MX(nf) = ((Mr2+1)*(dabs(Vn))+dsqrt(Vn*Vn*(Mr2-1)*(Mr2-1)+4*Mr2*cc*cc*dS*dS))/2
        endif

        !加粘性项SOS
        if(NXJSLX > 0) then

            !计算cshu
            if((YFPZCG > 1) .and. (YFGSLX > 0)) then  !粘性最大特征值的系数
                cshu = 2.
            elseif(YFGSLX > 0) then
                cshu = 2.
            else
                cshu = 4.
            endif
            cshu = cshu*(dmax1(dble(4)/3.,GAMMA))/LNS

            
            deltS = dabs(FXSL_MX(2,nf))+dabs(FXSL_MX(3,nf))
            deltS = deltS+dabs(FXSL_MX(4,nf))
            deltS = deltS/2.

            !网格体积
            tj = WGTJ(m)
            if(n > 0) tj = (tj+WGTJ(n))/2. 

            !计算温度
            RhoR = Vecdot(Qf(6:5+ZFGS),QTCS(1:ZFGS),ZFGS)
            Tf = Qf(5)/RhoR

            !计算层流粘性系数和热传导系数
            call Viscosity_parameter_CBT(Qf,Tf*LLWD,CMu,Ck)
            !无量纲化
            CMu=CMu/LLNXXS
            Ck=Ck/( TzGamma*CKQTCS*LLNXXS )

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

            zdtzz_nxx = (Ck*Qf(1)/RhoCp +TMu/TLPRANDTL)/Qf(1)     !最大特征值
            ZDTZZH_MX(nf) = ZDTZZH_MX(nf)+cshu*zdtzz_nxx*deltS*deltS/tj
        endif
        
    enddo
    !$OMP END DO

    !定义时间步长(实际上得到的是Vol/dtau)
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        zdtzz_nxx = 0.  !赋初值

        !计算projections of the control volume on planes(xy,xz,yz.etc)
        vctr(:) = 0.
        ! 计算Gamma
        RhoR = Vecdot(ZFBL(1:ZFGS,m),QTCS(1:ZFGS),ZFGS)
        Tmp_T = YSBL(5,m)/RhoR
        RhoCp = 0.d0
        do kj = 1,ZFGS
            call Cp_calc(kj,Tmp_T,Tmp_Cp)
            RhoCp = RhoCp + ZFBL(kj,m)*Tmp_Cp
        enddo
        Gamma = RhoCp/(RhoCp-RhoR)

        zdtzz_nxx = 0.  !赋初值
        if(NXJSLX > 0) then

            !计算cshu
            if((YFPZCG > 1) .and. (YFGSLX > 0)) then  !粘性最大特征值的系数
                cshu = 2.
            elseif(YFGSLX > 0) then
                cshu = 2.
            else
                cshu = 4.
            endif
            cshu = cshu*(dmax1(dble(4)/3.,GAMMA))/LNS

            Tm = YSBL(5,m)/RhoR
            !计算层流粘性系数和热传导系数
            Qf(1:5)=YSBL(1:5,m)
            Qf(6:5+ZFGS)=ZFBL(1:ZFGS,m)
            call Viscosity_parameter_CBT(Qf,Tm*LLWD,CMu,Ck)
            !无量纲化
            CMu=CMu/LLNXXS
            Ck=Ck/( TzGamma*CKQTCS*LLNXXS )

            TMu = 0.
            if(NXJSLX >= 20) TMu = TLNX(m)

            zdtzz_nxx = cshu*(Ck*Qf(1)/RhoCp +TMu/TLPRANDTL)/Qf(1)/WGTJ(m)     !最大特征值
        endif

        
        !zcx for debug
        if(YSBL(5,m)<0) YSBL(5,m)=0.01d0
        cc = dsqrt(Gamma*YSBL(5,m)/(YSBL(1,m))) 
        
        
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
        
        DDSJBC(m) = DDSJBC(m)/ (CFL_NS)

        !添加实时间步长
        if(SSJBS > DCDDCS) DDSJBC(m) = DDSJBC(m)+1.50*WGTJ(m)/DTREAL
    enddo
    !$OMP END DO
    !$OMP END PARALLEL
    end subroutine 