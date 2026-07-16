

!计算ReTheta模型的残值
subroutine CalResidReTheta(m,mf,ReThetaTm,FQReThetaM)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: m,mf    !定义变量
    real*8 FQReThetaM
    real*8, external :: ReThetaT,FThetaT
    real*8 rc,rw,dS,Vn,TMuF,CMuF,Tf
    real*8 Qf(5),QfL(5),QfR(5),ReThetaF,ReThetaL,ReThetaR    !Qf原始变量(面心)
    real*8 ReThetaTm,fxsl(2:4),VgrdF(2:4),ReThetaDeriv(2:4),ReThetaFDeriv(2:4)
    integer j,n,nf


    if(mf == 0) then

        !计算动量厚度雷诺数
        !VIP 为减少计算量,ReThetaTm传出后会在第二次调用时(mf==1)传入
        ReThetaTm = ReThetaT(m)    
        ReThetaDeriv(:) = CZ_NS(3:5,m)

    else
        !ReThetaTm无需反复计算，mf==1时使用传入值
        
        !计算格心梯度
        ReThetaDeriv(:) = 0
        do j = WGSYMXH(m-1)+1,WGSYMXH(m) !Green-Gauss Method
            nf = WGSYM(j); n = WGSYLJ(j)

            if(n > 0) then
                if((SFKY_WG(n) == 0) .or. (SFKY_WG(n) > 1))  then
                    ReThetaF = (RETHETA2(m)+RETHETA2(n))/2  !算术平均
                else
                    ReThetaF = RETHETA2(m)
                endif
            endif
            if((n < 0) .and. (n > -101)) ReThetaF = 0   !处理边界
            if((n < -100) .and. (n > -200)) ReThetaF = RETHETA2(m)
            if((n < -200) .and. (n > -300)) ReThetaF = RETHETA2(m)
            if((n < -300) .and. (n > -500)) ReThetaF = RETHETA2(m)

            if(m == MLJWG(1,nf)) ReThetaDeriv(:) = ReThetaDeriv(:)+ReThetaF*FXSL_MX(:,nf)   !求和
            if(m == MLJWG(2,nf)) ReThetaDeriv(:) = ReThetaDeriv(:)-ReThetaF*FXSL_MX(:,nf)
        enddo
        ReThetaDeriv(:) = ReThetaDeriv(:)/WGTJ(m)
    endif


    !开始残值项计算
    FQReThetaM = 0
    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
        nf = WGSYM(j); n = WGSYLJ(j); if(SFKY_M(nf) /= 0) cycle

        !计算面心参数
        QfL(:) = YSBL(:,m)
        if(n < 0) QfR(:) = YSBL(:,m)
        if(n > 0) then
            if((SFKY_WG(n) == 0) .or. (SFKY_WG(n) > 1))  then
                QfR(:) = YSBL(:,n)  !右值的选取
            else
                QfR(:) = YSBL(:,m)
            endif
        endif

        Qf(:) = (QfL(:)+QfR(:))/2; Tf = GAMMA_NS*Qf(5)/Qf(1)    !面心值的计算
        VgrdF(:) = 0
        if(SSJBS > DCDDCS) call Vgrdf_Node(nf,VgrdF)            !网格速度
        fxsl(:) = FXSL_MX(:,nf); if(m == MLJWG(2,nf)) fxsl(:) = -fxsl(:)
        dS = .slqm. fxsl(:)

        if(n > 0) then
            if((SFKY_WG(n) == 0) .or. (SFKY_WG(n) > 1))  then   !面心ReTheta值的计算
	            ReThetaF = (RETHETA2(m)+RETHETA2(n))/2.
                ReThetaL = RETHETA2(m); ReThetaR = RETHETA2(n) 
            else
	            ReThetaF = RETHETA2(m)
                ReThetaL = RETHETA2(m); ReThetaR = RETHETA2(m)
            endif
            if(SFKY_WG(n) == 0)  then                           !面心ReTheta导数值的计算
	            ReThetaFDeriv(:) = (ReThetaDeriv(:)+CZ_NS(3:5,n))/2
            else
	            ReThetaFDeriv(:) = ReThetaDeriv(:)
            endif

        else        !边界处理
	        ReThetaFDeriv(:) = ReThetaDeriv(:)

	        if(n > -100) ReThetaF = 0
            if((n < -200) .and. (n > -300)) ReThetaF = RETHETA2(m)
	        if((n < -100) .and. (n > -200)) then       !远场
	            rc = (Qf(2:4) .sldj. fxsl(:))/dS+5*(dsqrt(Tf))
	            rw = (UVW_inf .sldj. fxsl(:))/dS-5 
	            Vn = (rc+rw)/2

	            if(Vn <= 0) then        !Flow into the Boundary,wang
	                ReThetaF = ReThetaTm
	            else                    !Flow outoff the Boundary
	                ReThetaF = RETHETA2(m)
                endif
            endif

            ReThetaL = RETHETA2(m); ReThetaR = RETHETA2(m) 
        endif


        ! 对流项
        Vn = (Qf(2:4)-VgrdF(:)) .sldj. fxsl(:)
	    FQReThetaM = FQReThetaM-Qf(1)*ReThetaF*Vn+(dabs(Vn))*(QfR(1)*ReThetaR-QfL(1)*ReThetaL)/2.


        CMuF = (Tf**1.5)*(LLWD+110)/(Tf*LLWD+110)   !湍流粘性系数
        TMuF = TLNX(m)
        if(n > 0) then
            if(SFKY_WG(n) == 0) TMuF = (TMuF+TLNX(n))/2
        endif
        FQReThetaM = FQReThetaM+SIGMA_THETAT*(CMuF+TMuF)*(ReThetaFDeriv(:) .sldj. fxsl(:))/LNS
    enddo


    Tf = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
    CMuF = (Tf**1.5)*(LLWD+110)/(Tf*LLWD+110)   !湍流粘性系数
    Vn = YSBL(1,m)*YSBL(1,m)*(.yspfh. YSBL(2:4,m))
    FQReThetaM = FQReThetaM+C_THETAT*Vn*(ReThetaTm-RETHETA2(m))*(1-(FThetaT(m)))*WGTJ(m)*LNS/CMuF/500
    
    !加入非定常项
    if(SSJBS > DCDDCS) then
        FQReThetaM = FQReThetaM-(3*YSBL(1,m)*RETHETA2(m)*WGTJ(m)-4*YSBL1(1,m)*RETHETA21(m)*WGTJ1(m)+ &
                                                            YSBL2(1,m)*RETHETA22(m)*WGTJ2(m))/2./DTREAL
    endif
end subroutine CalResidReTheta



!经验关系式
!ReThetaT需要采用迭代法进行求解
function ReThetaT(m)
    use MODULE_CFD
    implicit none
    integer, intent(in) :: m    !定义变量
    integer i,j,nf
    real*8 ReThetaT,Qf(5)
    real*8 U,dUs,dUx,dUy,dUz,VDeriv(2:4,2:4)
    real*8 Tm,Cmu,Tu,LamdaT,LamdaT2,ReThetaT2,ThetaT
    real*8 FLamdaT,FLamdaTmin,ThetaTmin,ThetaTmax


    !计算格心的速度梯度
    VDeriv(:,:) = 0.
    if(YFPZCG >= 3) then   !如果已得到格心梯度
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
        VDeriv(:,:) = VDeriv(:,:)/WGTJ(m)  !计算梯度
    endif


    Tm = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
    CMu = (Tm**1.5)*(LLWD+110)/(Tm*LLWD+110)   !湍流粘性系数
    U = .slqm. YSBL(2:4,m); U = dmax1(U, 1.E-14)
    Tu = 100*(dsqrt(2*KWT(1,m)/3))/U; Tu = dmax1(0.027, Tu)

    dUx = YSBL(2:4,m) .sldj. VDeriv(2,2:4)
    dUy = YSBL(2:4,m) .sldj. VDeriv(3,2:4)
    dUz = YSBL(2:4,m) .sldj. VDeriv(4,2:4)  !矢量点积
    dUs = (YSBL(2,m)*dUx+YSBL(3,m)*dUy+YSBL(4,m)*dUz)/U/U
    LamdaT2 = LNS*YSBL(1,m)*dUs/CMu
    ReThetaT2 = LNS*YSBL(1,m)*U/CMu

    if(Tu <= 1.30000) then  !分段函数
        ReThetaT = 1173.51-589.428*Tu+0.2196/Tu/Tu
    else
        ReThetaT = 331.5*((Tu-0.5658)**(-0.671))
    endif

    if(dabs(LamdaT2) < 1.E-4) then  !施加限制条件
        ReThetaT = dmax1(ReThetaT, 20.)
        return
    endif
    ReThetaT2 = ReThetaT2/ReThetaT


    !迭代求解ThetaT
    nf = 0; ThetaTmin = 0; ThetaTmax = max(50*CKCD, 1.); FLamdaTmin = 1
    do
        nf = nf+1

        ThetaT = (ThetaTmin+ThetaTmax)/2; if((nf > 5) .and. (ThetaTmax-ThetaTmin < 1.E-5)) exit !收敛则跳出循环
        LamdaT = LamdaT2*ThetaT*ThetaT; LamdaT = dmax1(-0.100, dmin1(0.100, LamdaT))
        if(LamdaT <= 0) then    !分段函数
            FLamdaT = -12.986*LamdaT-123.66*LamdaT*LamdaT-405.689*LamdaT*LamdaT*LamdaT
            FLamdaT = 1-FLamdaT*(dexp(-((Tu/1.50000)**1.500000)))
        else
            FLamdaT = 1+0.275*(1-(dexp(-35*LamdaT)))*(dexp(-2*Tu))
        endif

        if((FLamdaTmin-ThetaTmin*ReThetaT2)*(FLamdaT-ThetaT*ReThetaT2) < 0) then    !新区间的选取
            ThetaTmax = ThetaT
        else
            ThetaTmin = ThetaT; FLamdaTmin = FLamdaT
        endif


        if(nf == 10000) then    !输出提示
            write(*,*) 'Iteration for ReThetaT is more than:', ThetaT
            pause
        endif
    enddo

    ReThetaT = dmax1(LNS*YSBL(1,m)*ThetaT*U/CMu, 20.)
end function ReThetaT


!经验关系式
function FThetaT(m)
    use MODULE_CFD
    implicit none
    integer, intent(in) :: m    !定义变量
    real*8 FThetaT
    real*8 delt,Fwake,U,Tm,CMu


    Tm = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
    CMu = (Tm**1.5)*(LLWD+110)/(Tm*LLWD+110)    !层流粘性系数
    U = .slqm. YSBL(2:4,m); U = dmax1(U, 1.E-14)  !Added by Liao 

    delt = RETHETA2(m)*CMu/YSBL(1,m)/U/LNS  !中间值
    delt = delt*7.5
    delt = 50*delt*WQD(m)*DWMZXJL(m)/U
    delt = (DWMZXJL(m)/delt)**4
    delt = dexp(-delt)

    Fwake = YSBL(1,m)*KWT(2,m)*((LNS*DWMZXJL(m))**2)/CMu  !中间值
    Fwake = Fwake*(1.E-5)
    Fwake = dexp(-(Fwake*Fwake))
    Fwake = Fwake*delt

    delt = (GAMMAT(m)-1/C_E2)/(1-1/C_E2)
    delt = 1-delt*delt
    FThetaT = dmin1(dmax1(Fwake,delt),1.)
end function FThetaT