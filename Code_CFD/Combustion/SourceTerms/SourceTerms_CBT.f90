    ! 暂时不考虑三体碰撞
    ! 不考虑平衡常数计算
    ! Caution : 化学反应公式中的参数都是有量纲的....
    subroutine SourceTerms_CBT(m,flux)
    use MODULE_CFD
    use Module_CBT
    use Module_Cmp
    implicit none
    integer i,j,m,pz_type
    real*8 Rf(FYFCGS),Rb(FYFCGS),Kf(FYFCGS),Kb(FYFCGS),flux(ZFGS)
    real*8 RhoR,Rho_aster,Tmp_T,T_aster,tmp,tmp_PZ

    !! debug
    !flux(1:ZFGS) = 0.d0
    !return
    !! debug

    ! 计算 T 
    RhoR  = Vecdot(ZFBL(:,m),QTCS(:),ZFGS)
    Tmp_T = YSBL(5,m) / RhoR
    T_aster = Tmp_T * CKWD


    ! 计算反应速率
    do j = 1,FYFCGS

        Kf(j) = ArrXS(1,j,1)*(T_aster**ArrXS(2,j,1))*exp(-ArrXS(3,j,1)/T_aster)
        Kb(j) = ArrXS(1,j,2)*(T_aster**ArrXS(2,j,2))*exp(-ArrXS(3,j,2)/T_aster)

        Rf(j) = Kf(j)
        Rb(j) = Kb(j)
        do i = 1,ZFGS
            !下面计算均为有量纲的量
            Rho_aster = ZFBL(i,m) * CKMD      ! 密度 kg/m3
            tmp = 1e-3*Rho_aster/MERZL(i)     ! 摩尔分数 mol/cm3
            if(HXDLXS(i,j,1)>0) then
                Rf(j) = Rf(j) * tmp**(HXDLXS(i,j,1))
            endif
            if(HXDLXS(i,j,2)>0) then
                Rb(j) = Rb(j) * tmp**(HXDLXS(i,j,2))
            endif
        end do

        ! 考虑三体碰撞
        pz_type = nint(SFSTPZ(j))

        if(pz_type > 0) then
            tmp_PZ = 0.d0
            do i = 1,ZFGS
                tmp_PZ = tmp_PZ + ZFPZXS(i,pz_type)*1E-3*CKMD*ZFBL(i,m)/MERZL(i)
            enddo
            
            Rf(j) = tmp_PZ*Rf(j)
            Rb(j) = tmp_PZ*Rb(j)
        endif  

    end do

    ! 计算源项flux
    flux(1:ZFGS) = 0.d0
    do i = 1,ZFGS

        do j = 1,FYFCGS
            tmp = HXDLXS(i,j,2) - HXDLXS(i,j,1)
            if(abs(tmp)>0.d0) then
                flux(i) = flux(i) + tmp*(Rf(j)-Rb(j))
            end if
        end do

        flux(i) = flux(i) * MERZL(i)                ! 源项生成速度 g/(cm3*s)
    end do

    ! 乘上体积，并无量纲化
    flux(1:ZFGS) = dble(1000)*flux(1:ZFGS)*CKCD/(CKYS*CKMD)*WGTJ(m) 

    end subroutine



    ! 计算化学反应源项的点雅可比矩阵
    subroutine ImpChemSource(m,ChemJcb)
    use MODULE_CFD
    use Module_CBT
    use Module_Cmp
    implicit none
    real*8 RhoR,Rho_aster,Tmp_T,T_aster,tmp_dlxs,tmp,tmp1,tmp2,tmp_PZ
    real*8 Kf(FYFCGS),Kb(FYFCGS)
    real*8 ChemJcb(ZFGS),Jacob(ZFGS,ZFGS),Rf1(FYFCGS),Rf2(FYFCGS),Rf1df(ZFGS,FYFCGS),Rf2df(ZFGS,FYFCGS),Rb1(FYFCGS),Rb2(FYFCGS),Rb1df(ZFGS,FYFCGS),Rb2df(ZFGS,FYFCGS)
    integer i,j,k,t,m,pz_type

    !! debug 
    !ChemJcb(1:ZFGS) = 0.d0
    !return
    !! debug end

    ! 计算 T 
    RhoR = Vecdot(ZFBL(:,m),QTCS(:),ZFGS)
    Tmp_T =YSBL(5,m) / RhoR
    T_aster = Tmp_T * CKWD

    ! 点火
    !if(XSJBS<1000) then
    !    if(ZB_GX(2,m)>-8.d0.and.ZB_GX(2,m)<-7.6d0.and.ZB_GX(4,m)<0.8) then
    !        T_aster = 3500
    !    endif
    !endif
    !ChemJcb(:) = 0.D0
    !RETURN

    ! 计算反应速率
    do j = 1,FYFCGS
        Kf(j) = ArrXS(1,j,1)*(T_aster**ArrXS(2,j,1))*exp(-ArrXS(3,j,1)/T_aster)
        Kb(j) = ArrXS(1,j,2)*(T_aster**ArrXS(2,j,2))*exp(-ArrXS(3,j,2)/T_aster)
    end do

    ! 化学反应速率第一项
    do j = 1,FYFCGS
        Rf1(j) = 1.d0
        Rb1(j) = 1.d0
        do i = 1,ZFGS
            Rho_aster = max(ZFBL(i,m),1e-16) * CKMD      ! 密度 kg/m3
            tmp       = 1e-3*Rho_aster/MERZL(i)          ! 摩尔分数 mol/cm3
            if(HXDLXS(i,j,1)>0) then
                Rf1(j) = Rf1(j) * tmp**(HXDLXS(i,j,1))
            endif
            if(HXDLXS(i,j,2)>0) then
                Rb1(j) = Rb1(j) * tmp**(HXDLXS(i,j,2))
            endif
        end do
    end do

    ! 考虑三体碰撞
    Rf2(:) = 1.d0
    Rb2(:) = 1.d0

    do k = 1,FYFCGS
        pz_type = nint(SFSTPZ(k))

        if(pz_type > 0) then
            tmp_PZ = 0.d0
            do i = 1,ZFGS
                tmp_PZ = tmp_PZ + ZFPZXS(i,pz_type)*1E-3*CKMD*ZFBL(i,m)/MERZL(i)
            enddo
            Rf2(k) = tmp_PZ
            Rb2(k) = tmp_PZ
        endif 
    end do

    !Rf2(:) = 1.d0
    !Rb2(:) = 1.d0

    ! 计算导数
    do j = 1,FYFCGS
        do i = 1,ZFGS

            Rf1df(i,j) = 0.d0
            Rb1df(i,j) = 0.d0
            if(HXDLXS(i,j,1)/=0) then
                Rf1df(i,j) = Rf1(j)*HXDLXS(i,j,1)/max(ZFBL(i,m),1e-16)
            endif
            if(HXDLXS(i,j,2)/=0) then
                Rb1df(i,j) = Rb1(j)*HXDLXS(i,j,2)/max(ZFBL(i,m),1e-16)
            endif

        end do
    end do

    ! 三体碰撞雅可比矩阵导数
    Rf2df(:,:) = 0.d0
    Rb2df(:,:) = 0.d0
    do k = 1,FYFCGS
        pz_type = nint(SFSTPZ(k))

        if(pz_type>0) then 
            do i = 1,ZFGS
                Rf2df(i,k) = ZFPZXS(i,pz_type)*1E-3*CKMD/MERZL(i)
                Rb2df(i,k) = Rf2df(i,k)
            enddo
        endif
    end do

    !Rf2df(:,:) = 0.d0
    !Rb2df(:,:) = 0.d0

    ! 做雅可比矩阵
    Jacob(1:ZFGS,1:ZFGS) = 0.D0
    do j = 1,ZFGS            ! 源项方程 j
        do i = 1,ZFGS        ! 求导变量 i
            do k = 1,FYFCGS

                tmp_dlxs = dble(HXDLXS(j,k,2) - HXDLXS(j,k,1))
                if(abs(tmp_dlxs)>0.d0) then 
                    tmp1 = Kf(k)*(Rf1df(i,k)*Rf2(k) + Rf1(k)*Rf2df(i,k))
                    tmp2 = Kb(k)*(Rb1df(i,k)*Rb2(k) + Rb1(k)*Rb2df(i,k))
                    Jacob(i,j) = Jacob(i,j) + tmp_dlxs*(tmp1-tmp2)
                endif
            enddo
        enddo      
    
        tmp = ChemJcb_Beta*MERZL(j)*dble(1000)*CKCD/(CKYS*CKMD)*WGTJ(m) 
        Jacob(:,j) = Jacob(:,j)*tmp
    enddo

    ! 计算对角阵
    ChemJcb(1:ZFGS) = 0.d0
    do j = 1,ZFGS
        do i = 1,ZFGS
            ChemJcb(j) = ChemJcb(j) + Jacob(i,j)*Jacob(i,j)
        enddo
        ChemJcb(j) = dsqrt(ChemJcb(j))
    enddo


    end subroutine
