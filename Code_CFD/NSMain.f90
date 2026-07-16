

!NS方程的主程序
subroutine NSSolver()
    use MODULE_CFD
    use Module_CBT
    implicit none
    real*8, external :: cvmgt   !定义变量
    real*8 czSum,flux(5),alpq,phiq,betq,t1,t2,Em
    integer i,j,m,n,nf,nf1,nf2,nn,iwg1,kj,kkk

    CZ_NS(:,:) = 0. !赋初值

    !首先对面行循环计算面上通量，并存储于GGBL中，在对网格进行循环，计算网格残差。
    !由于GGBL数组过小，不够保存所有面通量信息，所以对面进行分部求解，每次计算一部分面，再计入格心通量。
    kkk = -1; nn = WGZS(WGTSDQ)-WGZS(WGTSDQ-1)
    do
        kkk = kkk+1
        nf1 = MZS(WGTSDQ-1)+nn*kkk
        nf2 = MZS(WGTSDQ-1)+nn*(kkk+1); nf2 = min(nf2,MZS(WGTSDQ))  !设定循环
        iwg1 = WGZS(WGTSDQ-1)-nf1
    
        !$OMP PARALLEL NUM_THREADS(JCZS)
        !$OMP DO PRIVATE(flux)
        do nf = nf1+1,nf2                            !每次循环次数总数等于当前体网格总数
            if(SFKY_M(nf) /= 0) cycle
    
            call SpaceDiscretMain(nf,flux)           !空间离散
            GGBL(:,nf+iwg1) = flux(:)
        enddo
        !$OMP END DO
    
        !$OMP DO PRIVATE(nf)
        do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
            if(SFKY_WG(m) /= 0) cycle
    
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)         !循环面
                nf = WGSYM(j)
                if((nf <= nf1) .or. (nf > nf2) .or. SFKY_M(nf) /= 0) cycle; 
    
                if(m == MLJWG(1,nf)) CZ_NS(:,m) = CZ_NS(:,m)-GGBL(:,nf+iwg1)  !面连接网格较小编号通量为流出
                if(m == MLJWG(2,nf)) CZ_NS(:,m) = CZ_NS(:,m)+GGBL(:,nf+iwg1)  !面连接网格较大编号通量为流入
            enddo
        enddo
        !$OMP END DO
        !$OMP END PARALLEL

        if(nf2 == MZS(WGTSDQ)) exit
    enddo


    ! 添加轴对称源项
    !$OMP PARALLEL NUM_THREADS(JCZS)
    if(SFZDC==1) then
        !$OMP DO PRIVATE(flux)
        do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
            if(SFKY_WG(m) /= 0) cycle 
            call AxialSymmFlux(m,flux)
            CZ_NS(:,m) = CZ_NS(:,m) + flux(:)
            CZ_NS(3,m) = 0.d0
        enddo
        !$OMP END DO
        
    elseif(SFZDC==2) then
        !$OMP DO PRIVATE(flux)
        do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
            if(SFKY_WG(m) /= 0) cycle 
            call AxialSymmFlux_Y(m,flux)
            CZ_NS(:,m) = CZ_NS(:,m) + flux(:)
            CZ_NS(4,m) = 0.d0
        enddo
        !$OMP END DO
        
    endif
    !$OMP END PARALLEL

    
    

    if(SSJBS > DCDDCS) call CalUnsteadyFlux()   !求解非定常时间项

    !计算残值
    if(mod(XSJBS,JGBS_CZ) == 0) then
        if(WGTSDQ == 1) then
            ZDCZ_E = 0.; ZDCZ_RU = 0.; PJCZ_RU1 = 0.; PJCZ_RU2 = 0.; PJCZ_E1 = 0.; PJCZ_E2 = 0.
        endif

        !$OMP PARALLEL NUM_THREADS(JCZS)
        !$OMP DO REDUCTION(max:ZDCZ_E,ZDCZ_RU)
        do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
            if(SFKY_WG(m) /= 0) cycle
	        ZDCZ_E = max(ZDCZ_E,dabs(CZ_NS(5,m)))   !计算最大值
	        ZDCZ_RU = max(ZDCZ_RU,dabs(CZ_NS(1,m)))
        enddo
        !$OMP END DO
        !$OMP DO REDUCTION(+:PJCZ_RU1,PJCZ_RU2,PJCZ_E1,PJCZ_E2)
        do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
            if(SFKY_WG(m) /= 0) cycle
            PJCZ_RU1 = PJCZ_RU1+dabs(CZ_NS(1,m))    !求和以计算平均值
            PJCZ_RU2 = PJCZ_RU2+CZ_NS(1,m)*CZ_NS(1,m)
            PJCZ_E1 = PJCZ_E1+dabs(CZ_NS(5,m))
            PJCZ_E2 = PJCZ_E2+CZ_NS(5,m)*CZ_NS(5,m)
        enddo
        !$OMP END DO
        !$OMP END PARALLEL

        if(WGTSDQ == WGTSZS) then   !计算平均值
            n = 0
            do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
                if(SFKY_WG(m) == 0) n = n+1 !计算可用网格数目
            enddo
            PJCZ_RU1 = PJCZ_RU1/n; PJCZ_RU2 = dsqrt(PJCZ_RU2/n)
            PJCZ_E1 = PJCZ_E1/n; PJCZ_E2 = dsqrt(PJCZ_E2/n)
        endif
    endif



    !计算湍流模型和NS方程的当地时间步长,并获得Jacob矩阵的最大特征值
    call CalLocalDt


    call TimeMarchMain()                    !时间积分


    !进行流场数据的更新
    alpq = -0.2; phiq = 1./0.5; betq = 1.0 + alpq*phiq


    !$OMP PARALLEL NUM_THREADS(JCZS)

    !施加残值限制
    !!$OMP DO PRIVATE(n,nn,czSum)
    !do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
    !    if(SFKY_WG(m) /= 0) cycle
    !
    !    do i = 1,5
    !        if(isnan(CZ_NS(i,m))) then
    !            nn = 0; czSum = 0.  !赋初值
    !            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
    !                n =WGSYLJ(j); if(n < 0) cycle; if(SFKY_WG(n) /= 0) cycle
    !                if(isnan(CZ_NS(i,n))) cycle
    !                nn = nn+1; czSum = czSum+CZ_NS(i,n) !求和
    !            enddo
    !
    !            if(nn > 0) CZ_NS(i,m) = czSum/nn
    !        endif
    !
    !        !if(dabs(CZ_NS(i,m)) > 1.) CZ_NS(i,m) = dsign(dble(1),CZ_NS(i,m))   !施加残值限制: 每次待更新残值不得大于1（绝对值）
    !    enddo
    !enddo
    !!$OMP END DO

    !做残差光顺（两次雅克比迭代）
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)    !记录初值
        GGBL(:,m) = CZ_NS(:,m)
    enddo
    !$OMP END DO

    !第一次雅克比迭代
    !$OMP DO PRIVATE(n,czSum,flux)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle; if(LLMHS > 0.8) cycle

        flux(:) = 0.    !赋初值
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            n = WGSYLJ(j)
            if(n < 0) flux(:) = flux(:)+CZ_NS(:,m)
            if(n > 0) then  !有邻居
                if(SFKY_WG(n) /= 0) then
                    flux(:) = flux(:)+CZ_NS(:,m)
                else
                    flux(:) = flux(:)+CZ_NS(:,n)
                endif
            endif
        enddo

        czSum = 1.+0.3*(WGSYMXH(m)-WGSYMXH(m-1))    !中间变量
        do kj = 1,5
            CZ_NS(kj,m) = (GGBL(kj,m)+0.3*flux(kj))/czSum
        enddo
    enddo
    !$OMP END DO

    !第二次雅克比迭代
    !$OMP DO PRIVATE(n,czSum,flux)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle; if(LLMHS > 0.8) cycle

        flux(:) = 0.   !赋初值
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            n = WGSYLJ(j)
            if(n < 0) flux(:) = flux(:)+CZ_NS(:,m)
            if(n > 0) then  !有邻居
                if(SFKY_WG(n) /= 0) then
                    flux(:) = flux(:)+CZ_NS(:,m)
                else
                    flux(:) = flux(:)+CZ_NS(:,n)
                endif
            endif
        enddo

        czSum = 1.+0.3*(WGSYMXH(m)-WGSYMXH(m-1))   !中间变量
        do kj = 1,5
            CZ_NS(kj,m) = (GGBL(kj,m)+0.3*flux(kj))/czSum
        enddo
    enddo
    !$OMP END DO


    !更新流场参数
    !$OMP DO PRIVATE(t1,t2,Em,flux)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        !对dQ的密度项进行限制
        t1 = CZ_NS(1,m)/YSBL(1,m)
        t2 = CZ_NS(1,m)/( betq + abs(t1)*phiq )
        CZ_NS(1,m) = cvmgt(t2,CZ_NS(1,m),(t1 < alpq))   !连续方程的残值

        !对dQ的能量项进行限制
        Em = YSBL(5,m)/(GAMMA_NS-1.)+YSBL(1,m)*(.yspfh. YSBL(2:4,m))/2
        t1 = CZ_NS(5,m)/Em
        t2 = CZ_NS(5,m)/( betq + abs(t1)*phiq )
        CZ_NS(5,m) = cvmgt(t2,CZ_NS(5,m),(t1 < alpq))   !能量方程的残值

        !Q = Q + dQ(Q为守恒变量)
        flux(1) = YSBL(1,m)   !变量借用
        flux(2:4) = YSBL(1,m)*YSBL(2:4,m)
        flux(5) = Em
        flux(:) = flux(:)+CZ_NS(:,m)

        !守恒变量=>原始变量
        YSBL(1,m) = flux(1)
 	    YSBL(2:4,m) = flux(2:4)/flux(1)

        !对dP做限制
        Em = (GAMMA_NS-1.)*(flux(5)-YSBL(1,m)*(.yspfh. YSBL(2:4,m))/2)    !Initial New P
        t1 = (Em-YSBL(5,m))/Em; Em = Em-YSBL(5,m)    !Residual of P
        t2 = Em/( betq + abs(t1)*phiq )
        Em = cvmgt(t2,Em,(t1 < alpq))
 	    YSBL(5,m) = YSBL(5,m)+Em    !New P
    enddo
    !$OMP END DO


    !施加流场值限制
    !$OMP DO REDUCTION(+:iMin_Ru,iMax_Ru,iMin_P,iMax_P)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        if(YSBL(1,m) < RUMIN) then  !密度
	        YSBL(1,m) = RUMIN
	        iMin_Ru = iMin_Ru+1
	    endif
        if(YSBL(1,m) > RUMAX) then  !密度
	        YSBL(1,m) = RUMAX
	        iMax_Ru = iMax_Ru+1
	    endif

        if(YSBL(5,m) < PMIN) then  !压强
	        YSBL(5,m) = PMIN
	        iMin_P = iMin_P+1
	    endif
        if(YSBL(5,m) > PMAX) then  !压强
	        YSBL(5,m) = PMAX
	        iMax_P = iMax_P+1
	    endif
    enddo
    !$OMP END DO
    !$OMP END PARALLEL
end subroutine NSSolver



!非定常通量项
subroutine CalUnsteadyFlux()
    use MODULE_CFD
    implicit none
    real*8 Em,Em1,Em2   !定义变量
    integer m,kj

    !原始变量==>守恒变量
    !$OMP PARALLEL DO PRIVATE(Em,Em1,Em2) NUM_THREADS(JCZS)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        CZ_NS(1,m) = CZ_NS(1,m)-(3*YSBL(1,m)*WGTJ(m)-4*YSBL1(1,m)*WGTJ1(m)+YSBL2(1,m)*WGTJ2(m))/2./DTREAL

        do kj = 2,4     !动量方程
            Em = YSBL(1,m)*YSBL(kj,m)
            Em1 = YSBL1(1,m)*YSBL1(kj,m)
            Em2 = YSBL2(1,m)*YSBL2(kj,m)
            CZ_NS(kj,m) = CZ_NS(kj,m)-(3*Em*WGTJ(m)-4*Em1*WGTJ1(m)+Em2*WGTJ2(m))/2./DTREAL
        enddo

        Em = YSBL(5,m)/(GAMMA_NS-1.)+YSBL(1,m)*(.yspfh. YSBL(2:4,m))/2  !能量
        Em1 = YSBL1(5,m)/(GAMMA_NS-1.)+YSBL1(1,m)*(.yspfh. YSBL1(2:4,m))/2
        Em2 = YSBL2(5,m)/(GAMMA_NS-1.)+YSBL2(1,m)*(.yspfh. YSBL2(2:4,m))/2
        CZ_NS(5,m) = CZ_NS(5,m)-(3*Em*WGTJ(m)-4*Em1*WGTJ1(m)+Em2*WGTJ2(m))/2./DTREAL
    enddo
    !$OMP END PARALLEL DO
end subroutine CalUnsteadyFlux


!两个变量是选取函数
function cvmgt(a,b,c)
    logical c   !变量定义
    real*8 a,b,cvmgt

    if(c) then
        cvmgt = a
    else
        cvmgt = b
    endif
end function cvmgt
