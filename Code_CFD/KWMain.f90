

!隐式求解kw两方程湍流模型，隐式矩阵通过差分数值求解，不考虑两方程变量的耦合
!CZ_NS(1:2,m)为CZ_K和CZ_W; CZ_NS(3:5,m)为K的空间导数
!GGBL(1:2,m)为CZ_K2和CZ_W2; GGBL(3:5,m)为W的空间导数
subroutine KWSolver()
    use MODULE_CFD
    implicit none
    real*8 KWf(2),eps(2),FQKWM(2)
    real*8 czSum,Tm,CMu,Tao1,Tao3,TaoA,F2,TMin
    integer j,k,m,n,nf,mf,nn

    !$OMP PARALLEL NUM_THREADS(JCZS)

    !计算空间导数和涡强度: Green-Gauss
    !$OMP DO PRIVATE(n,nf,Tm,CMu,KWf)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        CZ_NS(:,m) = 0.; GGBL(:,m) = 0. !赋初值
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j); n = WGSYLJ(j)

            if(n > 0) then
                if(SFKY_WG(n) /= 0) then    !计算面心值
                    KWf(:) = KWT(:,m)
                else
                    KWf(:) = (KWT(:,m)+KWT(:,n))/2.
                endif
            endif
            if((n < 0) .and. (n > -101)) then   !物面边界条件处理
                Tm = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
                CMu = (Tm**1.5)*(LLWD+110)/(Tm*LLWD+110)

                KWf(1) = 0.
                KWf(2) = 60.*CMu/(0.07500*YSBL(1,m)*(DWMZXJL(m)*LNS)**2)
            endif
            if((n < -100) .and. (n > -200)) KWf(:) = KWFLOW(:)   !边界条件处理
            if((n < -200) .and. (n > -300)) KWf(:) = KWT(:,m)
            if((n < -300) .and. (n > -500)) KWf(:) = KWFLOW(:)

            if(m == MLJWG(1,nf)) then
                CZ_NS(3:5,m) = CZ_NS(3:5,m)+KWf(1)*FXSL_MX(:,nf)    !求和
                GGBL(3:5,m) = GGBL(3:5,m)+KWf(2)*FXSL_MX(:,nf)
            else
                CZ_NS(3:5,m) = CZ_NS(3:5,m)-KWf(1)*FXSL_MX(:,nf)
                GGBL(3:5,m) = GGBL(3:5,m)-KWf(2)*FXSL_MX(:,nf)
            endif
        enddo
        CZ_NS(3:5,m) = CZ_NS(3:5,m)/WGTJ(m) !得到导数
        GGBL(3:5,m) = GGBL(3:5,m)/WGTJ(m)
    enddo
    !$OMP END DO

    !求解残值,并计算导数CZ_K2/CZ_W2,变量借用
    !$OMP DO PRIVATE(KWf,eps,FQKWM)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        call CalResidKW(m,0,FQKWM)    !计算残值
	    CZ_NS(1:2,m) = FQKWM(:)

        KWf(:) = KWT(:,m)
	    eps(1) = dmax1(KWf(1)/100.,dble(1.E-4))
	    eps(2) = dmax1(KWf(2)/100.,dble(1.E-4))

	    KWT(1,m) = KWf(1)+eps(1)
	    call CalResidKW(m,1,FQKWM)     !计算残值
	    KWT(1,m) = KWf(1)
        GGBL(1,m) = (FQKWM(1)-CZ_NS(1,m))/eps(1)/YSBL(1,m)   !采用数值方法计算导数,变量借用

	    KWT(2,m) = KWf(2)+eps(2)
	    call CalResidKW(m,2,FQKWM)     !计算残值
	    KWT(2,m) = KWf(2)
        GGBL(2,m) = (FQKWM(2)-CZ_NS(2,m))/eps(2)/YSBL(1,m)

        GGBL(1,m) = DDSJBC(m)-GGBL(1,m)   !采用数值方法计算导数,变量借用
        GGBL(2,m) = DDSJBC(m)-GGBL(2,m)
    enddo
    !$OMP END DO
    !$OMP END PARALLEL

    !采用点隐式方法(Point-Implicit method)进行时间推进
    !$OMP PARALLEL DO NUM_THREADS(JCZS)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle
	    CZ_NS(1,m) = CZ_NS(1,m)/GGBL(1,m)
	    CZ_NS(2,m) = CZ_NS(2,m)/GGBL(2,m)
    enddo
    !$OMP END PARALLEL DO

    !$OMP PARALLEL NUM_THREADS(JCZS)
    !施加残值限制: K方程
    !$OMP DO PRIVATE(n,nn,czSum)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        !若出现NAN,取周围平均值
        if(isnan(CZ_NS(1,m))) then
            nn = 0; czSum = 0.  !赋初值
	        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
	            n = WGSYLJ(j); if(n < 0) cycle; if(SFKY_WG(n) /= 0) cycle
    	        if(isnan(CZ_NS(1,n))) cycle
    	        nn = nn+1; czSum = czSum+CZ_NS(1,n)
	        enddo

            if(nn > 0) then
                CZ_NS(1,m) = czSum/nn   !平均值
            else
                CZ_NS(1,m) = 0.
	        endif
	    endif

        czSum = dmin1(KWT(1,m)/100, dble(0.001))
        CZ_NS(1,m) =  dmax1(dmin1(CZ_NS(1,m),czSum),-czSum) !施加限制
    enddo
    !$OMP END DO

    !施加残值限制: W方程
    !$OMP DO PRIVATE(n,nn,czSum)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        if(isnan(CZ_NS(2,m))) then
            nn = 0; czSum = 0.  !赋初值
	        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
	            n = WGSYLJ(j); if(n < 0) cycle; if(SFKY_WG(n) /= 0) cycle
    	        if(isnan(CZ_NS(2,n))) cycle
    	        nn = nn+1; czSum = czSum+CZ_NS(2,n)
	        enddo

            if(nn > 0) then
                CZ_NS(2,m) = czSum/nn  !平均值
            else
                CZ_NS(2,m) = 0.
            endif
	    endif

        czSum = dmin1(KWT(2,m)/100, dble(0.01))
        CZ_NS(2,m) =  dmax1(dmin1(CZ_NS(2,m),czSum),-czSum) !施加限制
    enddo
    !$OMP END DO

    !更新工作变量
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle
        KWT(:,m) =  KWT(:,m)+CZ_NS(1:2,m)/YSBL(1,m)
	    KWT(1,m) = dmax1(KWT(1,m),KWFLOW(1)*(1.E-5))
	    KWT(2,m) = dmax1(KWT(2,m),KWFLOW(2)*(1.E-5))
    enddo
    !$OMP END DO

    !计算湍流粘性系数
    !$OMP DO PRIVATE(Tm,CMu,Tao1,Tao3,TaoA,F2,TMin)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        if(NXJSLX == 30) then
	        TMin = 1.
        else
            Tm = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
            CMu = (Tm**1.5)*(LLWD+110)/(Tm*LLWD+110)
            Tao1 = 500.*CMu/(YSBL(1,m)*KWT(2,m)*DWMZXJL(m)*DWMZXJL(m)*LNS*LNS)
            Tao3 = (dsqrt(KWT(1,m)))/(CMu_KW*KWT(2,m)*DWMZXJL(m)*LNS)
  	        TaoA = dmax1(Tao1,2.*Tao3)
 	        F2 = dtanh(TaoA*TaoA)
	        TMin = dmin1(dble(1),A1_KW*LNS*KWT(2,m)/F2/WQD(m))
	    endif

	    TLNX(m) = TMin*YSBL(1,m)*KWT(1,m)/KWT(2,m)    !湍流粘性系数
        TLNX(m) = dmin1(TLNX(m),dble(1.E+5))
    enddo
    !$OMP END DO
    !$OMP END PARALLEL

    if(WGTSDQ == 1) then
        ZDCZ_K = 0.; PJCZ_K = 0.; PJCZ_K2 = 0.
        ZDCZ_W = 0.; PJCZ_W = 0.; PJCZ_W2 = 0.
    endif

    !计算最大残值和平均残值
    !$OMP PARALLEL NUM_THREADS(JCZS)
    !$OMP DO REDUCTION(max: ZDCZ_K,ZDCZ_W)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle
	    ZDCZ_K = dmax1(ZDCZ_K, dabs(CZ_NS(1,m)))   
	    ZDCZ_W = dmax1(ZDCZ_W, dabs(CZ_NS(2,m)))   
    enddo
    !$OMP END DO
    !$OMP DO REDUCTION(+: PJCZ_K,PJCZ_K2,PJCZ_W,PJCZ_W2)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle
	    PJCZ_K = PJCZ_K+dabs(CZ_NS(1,m))   
	    PJCZ_K2 = PJCZ_K2+CZ_NS(1,m)*CZ_NS(1,m)
	    PJCZ_W = PJCZ_W+dabs(CZ_NS(2,m))   
	    PJCZ_W2 = PJCZ_W2+CZ_NS(2,m)*CZ_NS(2,m)
    enddo
    !$OMP END DO
    !$OMP END PARALLEL

    if(WGTSDQ == WGTSZS) then
        nf = 0
        do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
            if(SFKY_WG(m) == 0) nf = nf+1
        enddo
        PJCZ_K = PJCZ_K/nf; PJCZ_K2 = dsqrt(PJCZ_K2/nf)
        PJCZ_W = PJCZ_W/nf; PJCZ_W2 = dsqrt(PJCZ_W2/nf)
    endif
end subroutine KWSolver
