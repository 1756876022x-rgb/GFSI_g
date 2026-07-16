
    !***********************************************************
    !这一文件包含了本文的所有迎风通量格式
    !输入参数：面心法向矢量,面左右两侧原始变量,面心网格运动速度
    !输出参数：面无粘通量
    !***********************************************************

    
    
    
    
    !中心格式
    subroutine Central(fxsl,QfL,QfR,VgrdF,flux)
    use MODULE_CFD
    implicit none
    real*8, intent (in) :: fxsl(2:4),QfL(5),QfR(5),VgrdF(2:4) !定义变量
    real*8 Vn,Ef
    real*8 Qf(5),flux(5)
    integer kj

    !中心项Qf,Vn
    Qf(:) = (QfL(:)+QfR(:))/2.                              
    Ef = Qf(5)/(GAMMA_NS-1.)+Qf(1)*(.yspfh. Qf(2:4))/2.
    Vn = (Qf(2:4)-VgrdF(:)) .sldj. fxsl(:)

    !中心项通量
    flux(1) = Qf(1)*Vn
    do kj = 2,4
        flux(kj) = Qf(1)*Vn*Qf(kj)+Qf(5)*fxsl(kj)
    enddo
    flux(5) = (Ef+Qf(5))*Vn+Qf(5)*(VgrdF(:) .sldj. fxsl(:))
    end subroutine Central
    

    
    

    !Roe格式
    subroutine Roe_old(fxsl,QfL,QfR,VgrdF,flux)
    use MODULE_CFD
    implicit none
    real*8, intent (in) :: fxsl(2:4),QfL(5),QfR(5),VgrdF(2:4) !定义变量
    real*8 fctr,V2,Vn,dVn,cc,c2,delta,HfL,HfR,Hf
    real*8 bLamda1,bLamda2,bLamda3,sigma,Ef
    real*8 Qf(5),dQf(5),flux(5),DD(5)
    integer kj

    !Roe格式中心项Qf,Vn
    Qf(:) = (QfL(:)+QfR(:))/2.
    Ef = Qf(5)/(GAMMA_NS-1.)+Qf(1)*(.yspfh. Qf(2:4))/2.
    Vn = (Qf(2:4)-VgrdF(:)) .sldj. fxsl(:)

    !Roe格式中心项通量
    flux(1) = Qf(1)*Vn
    do kj = 2,4
        flux(kj) = Qf(1)*Vn*Qf(kj)+Qf(5)*fxsl(kj)
    enddo
    flux(5) = (Ef+Qf(5))*Vn+Qf(5)*(VgrdF(:) .sldj. fxsl(:))

    !左右之差
    dQf(:) = QfR(:)-QfL(:)

    !Roe平均
    HfL = GAMMA_NS*QfL(5)/(GAMMA_NS-1.)/QfL(1)+(.yspfh. QfL(2:4))/2	    !左侧面上总焓值
    HfR = GAMMA_NS*QfR(5)/(GAMMA_NS-1.)/QfR(1)+(.yspfh. QfR(2:4))/2     !右侧面上总焓值
    fctr = dsqrt(QfR(1)/QfL(1))
    Qf(1) = dsqrt(QfL(1)*QfR(1))
    do kj = 2,4
        Qf(kj) = (QfL(kj)+QfR(kj)*fctr)/(1.+fctr)   
    enddo
    Hf = (HfL+HfR*fctr)/(1.+fctr)

    V2 = (.yspfh. Qf(2:4))/2
    Vn = Qf(2:4) .sldj. fxsl(:)
    dVn = dQf(2:4) .sldj. fxsl(:)
    c2 = (GAMMA_NS-1.)*(Hf-V2)
    cc = dsqrt(c2)

    !特征值
    bLamda1 = dabs(Vn)      
    bLamda2 = dabs(Vn+cc)
    bLamda3 = dabs(Vn-cc)

    !熵修正
    if(YFGSLX == 11) then
        delta = 0.2
        if(bLamda2 < delta) bLamda2 = (bLamda2*bLamda2+delta*delta)/delta/2
        if(bLamda3 < delta) bLamda3 = (bLamda3*bLamda3+delta*delta)/delta/2
    endif

    !计算耗散通量
    fctr = dQf(1)-dQf(5)/c2
    DD(1) = bLamda1*fctr
    do kj = 2,4
        DD(kj) = bLamda1*(fctr*Qf(kj)+Qf(1)*(dQf(kj)-dVn*fxsl(kj)))
    enddo
    DD(5) = bLamda1*(fctr*V2+Qf(1)*((Qf(2:4) .sldj. dQf(2:4))-dVn*Vn))

    fctr = bLamda2*(dQf(5)+Qf(1)*cc*dVn)/c2/2.
    DD(1) = DD(1)+fctr
    do kj = 2,4
        DD(kj) = DD(kj)+fctr*(Qf(kj)+cc*fxsl(kj))
    enddo
    DD(5) = DD(5)+fctr*(Hf+cc*Vn)

    fctr = bLamda3*(dQf(5)-Qf(1)*cc*dVn)/c2/2.
    DD(1) = DD(1)+fctr
    do kj = 2,4
        DD(kj) = DD(kj)+fctr*(Qf(kj)-cc*fxsl(kj))
    enddo
    DD(5) = DD(5)+fctr*(Hf-cc*Vn)

    sigma = 1.d0    !这一参数用于人为控制耗散的大小,标准Roe格式中取1

    do kj = 1,5     !通量项
        flux(kj) = flux(kj)-DD(kj)*sigma/2.
    enddo
    end subroutine
    
    
    
    
    
    
    subroutine Roe(fxsl,QfL,QfR,VgrdF,flux)
    use MODULE_CFD
    implicit none
    real*8, intent (in) :: fxsl(2:4),QfL(5),QfR(5),VgrdF(2:4) !定义变量
    real*8 fctr,V2,Vn,dVn,cc,c2,delta,HfL,HfR,Hf
    real*8 bLamda1,bLamda2,bLamda3,sigma,Ef
    real*8 Qf(5),dQf(5),flux(5),DD(5)
    integer kj

    !Roe格式中心项Qf,Vn
    Qf(:) = QfL(:)                      
    Ef = Qf(5)/(GAMMA_NS-1.)+Qf(1)*(.yspfh. Qf(2:4))/2.
    Vn = (Qf(2:4)-VgrdF(:)) .sldj. fxsl(:)

    !Roe格式中心项通量
    flux(1) = Qf(1)*Vn
    do kj = 2,4
        flux(kj) = Qf(1)*Vn*Qf(kj)+Qf(5)*fxsl(kj)
    enddo
    flux(5) = (Ef+Qf(5))*Vn+Qf(5)*(VgrdF(:) .sldj. fxsl(:))
    
    !Roe格式中心项Qf,Vn
    Qf(:) = QfR(:)                        
    Ef = Qf(5)/(GAMMA_NS-1.)+Qf(1)*(.yspfh. Qf(2:4))/2.
    Vn = (Qf(2:4)-VgrdF(:)) .sldj. fxsl(:)

    !Roe格式中心项通量
    flux(1) = flux(1) + Qf(1)*Vn
    do kj = 2,4
        flux(kj) = flux(kj) + Qf(1)*Vn*Qf(kj)+Qf(5)*fxsl(kj)
    enddo
    flux(5) = flux(5) + (Ef+Qf(5))*Vn+Qf(5)*(VgrdF(:) .sldj. fxsl(:))

    !左右之差
    dQf(:) = QfR(:)-QfL(:)

    !Roe平均
    HfL = GAMMA_NS*QfL(5)/(GAMMA_NS-1.)/QfL(1)+(.yspfh. QfL(2:4))/2	    !左侧面上总焓值
    HfR = GAMMA_NS*QfR(5)/(GAMMA_NS-1.)/QfR(1)+(.yspfh. QfR(2:4))/2     !右侧面上总焓值
    fctr = dsqrt(QfR(1)/QfL(1))
    Qf(1) = dsqrt(QfL(1)*QfR(1))
    do kj = 2,4
        Qf(kj) = (QfL(kj)+QfR(kj)*fctr)/(1.+fctr)   
    enddo
    Hf = (HfL+HfR*fctr)/(1.+fctr)

    V2 = (.yspfh. Qf(2:4))/2
    Vn = Qf(2:4) .sldj. fxsl(:)
    dVn = dQf(2:4) .sldj. fxsl(:)
    c2 = (GAMMA_NS-1.)*(Hf-V2)
    cc = dsqrt(c2)

    !特征值
    bLamda1 = dabs(Vn)      
    bLamda2 = dabs(Vn+cc)
    bLamda3 = dabs(Vn-cc)

    !熵修正
    if(YFGSLX == 11) then
        delta = 0.2
        if(bLamda2 < delta) bLamda2 = (bLamda2*bLamda2+delta*delta)/delta/2
        if(bLamda3 < delta) bLamda3 = (bLamda3*bLamda3+delta*delta)/delta/2
    endif

    !计算耗散通量
    fctr = dQf(1)-dQf(5)/c2
    DD(1) = bLamda1*fctr
    do kj = 2,4
        DD(kj) = bLamda1*(fctr*Qf(kj)+Qf(1)*(dQf(kj)-dVn*fxsl(kj)))
    enddo
    DD(5) = bLamda1*(fctr*V2+Qf(1)*((Qf(2:4) .sldj. dQf(2:4))-dVn*Vn))

    fctr = bLamda2*(dQf(5)+Qf(1)*cc*dVn)/c2/2.
    DD(1) = DD(1)+fctr
    do kj = 2,4
        DD(kj) = DD(kj)+fctr*(Qf(kj)+cc*fxsl(kj))
    enddo
    DD(5) = DD(5)+fctr*(Hf+cc*Vn)

    fctr = bLamda3*(dQf(5)-Qf(1)*cc*dVn)/c2/2.
    DD(1) = DD(1)+fctr
    do kj = 2,4
        DD(kj) = DD(kj)+fctr*(Qf(kj)-cc*fxsl(kj))
    enddo
    DD(5) = DD(5)+fctr*(Hf-cc*Vn)

    sigma = 1.d0    !这一参数用于人为控制耗散的大小,标准Roe格式中取1

    do kj = 1,5     !通量项
        flux(kj) = 0.5d0 * flux(kj) - DD(kj)*sigma/2.
    enddo
    end subroutine Roe
    
    
    




    !带预处理的Roe格式
    subroutine PreRoe(dS,fxsl,QfL,QfR,VgrdF,flux)
    use MODULE_CFD
    implicit none
    real*8, intent (in) :: dS,fxsl(2:4),QfL(5),QfR(5),VgrdF(2:4)  !定义变量
    real*8 fctr,Vn,dVn,Mr2,c2,Ur,Tf,Ef,CMuF
    real*8 bLamda1,bLamda2,bLamda3
    real*8 Qf(5),dQf(5),flux(5),DD(5)
    real*8 cStar,MStar,sigma
    integer kj

    !Roe格式中心项,Qf,Ef,Vn
    Qf(:) = (QfL(:)+QfR(:))/2.                              
    Ef = Qf(5)/(GAMMA_NS-1.)+Qf(1)*(.yspfh. Qf(2:4))/2.
    Vn = (Qf(2:4)-VgrdF(:)) .sldj. fxsl(:)

    !Roe格式中心项通量
    flux(1) = Qf(1)*Vn
    do kj = 2,4
        flux(kj) = Qf(1)*Vn*Qf(kj)+Qf(5)*fxsl(kj)
    enddo
    flux(5) = (Ef+Qf(5))*Vn+Qf(5)*(VgrdF(:) .sldj. fxsl(:))

    !左右之差
    dQf(:) = QfR(:)-QfL(:)

    !Roe平均
    fctr = dsqrt(QfR(1)/QfL(1))
    Qf(1) = dsqrt(QfL(1)*QfR(1))
    do kj = 2,5
        Qf(kj) = (QfL(kj)+QfR(kj)*fctr)/(1.+fctr)   
    enddo

    Vn = Qf(2:4) .sldj. fxsl(:)
    dVn = dQf(2:4) .sldj. fxsl(:)
    c2 = GAMMA_NS*Qf(5)/Qf(1)

    !计算参考速度
    Ur = dmin1(dmax1(.slqm. Qf(2:4), dble(0.0001)), dsqrt(c2))

    if(NXJSLX > 0) then
        Tf = GAMMA_NS*Qf(5)/Qf(1)
        CMuF = (Tf**1.5)*(LLWD+110)/(Tf*LLWD+110)
        Ur = dmax1(Ur, CMuF/(dsqrt(dS))/Qf(1))
    endif

    fctr = (1-Ur*Ur/c2)/2
    Mr2 = dmin1(dble(1), dmax1((.yspfh. Qf(2:4))/c2, 3.*LLMHS*LLMHS, dble(0.001))) 

    !特征值
    bLamda1 = dabs(Vn)  
    bLamda2 = ((Mr2+1)*(dabs(Vn))+dsqrt(Vn*Vn*(Mr2-1)*(Mr2-1)+4*Mr2*c2))/2
    bLamda3 = ((Mr2+1)*(dabs(Vn))-dsqrt(Vn*Vn*(Mr2-1)*(Mr2-1)+4*Mr2*c2))/2

    cStar = (dabs(bLamda2)+dabs(bLamda3))/2
    MStar = (dabs(bLamda2)-dabs(bLamda3))/(dsqrt(Vn*Vn*fctr*fctr+Ur*Ur))/2
    bLamda2 = MStar*dVn+(cStar-(1-2*fctr)*bLamda1-fctr*Vn*MStar)*dQf(5)/Qf(1)/Ur/Ur  !delt_u
    bLamda3 = MStar*dQf(5)+(cStar-bLamda1+fctr*Vn*MStar)*Qf(1)*dVn                           !delt_P

    DD(1) = bLamda1*(QfR(1)-QfL(1))
    DD(2:4) = bLamda1*(QfR(1)*QfR(2:4)-QfL(1)*QfL(2:4))
    Ef = (QfR(5)-QfL(5))/(GAMMA_NS-1.)+QfR(1)*(.yspfh. QfR(2:4))/2.-QfL(1)*(.yspfh. QfL(2:4))/2.
    DD(5) = bLamda1*Ef

    DD(1) = DD(1)+bLamda2*Qf(1)
    DD(2:4) = DD(2:4)+bLamda2*Qf(1)*Qf(2:4)
    Ef = Qf(5)/(GAMMA_NS-1.)+Qf(1)*(.yspfh. Qf(2:4))/2.
    DD(5) = DD(5)+bLamda2*(Ef+Qf(5))

    DD(2:4) = DD(2:4)+bLamda3*fxsl(:)
    DD(5) = DD(5)+bLamda3*Vn

    sigma = 1.d0 !这一参数用于人为控制耗散的大小,标准Roe格式中取1

    do kj = 1,5  !通量项
        flux(kj) = flux(kj)-DD(kj)*sigma/2.
    enddo
    end subroutine PreRoe





    !Steger-Warming的FVS格式,输入fxsl,QfL和QfR,输出flux
    subroutine Steger_Warming(fxsl,QfL,QfR,VgrdF,flux)
    use MODULE_CFD
    implicit none
    real*8, intent (in) ::  fxsl(2:4),QfL(5),QfR(5),VgrdF(2:4)  !定义变量
    integer k,kj
    real*8 flux(5),Qf(5)
    real*8 fctr,Vn,V2,Tf,Hf,cc,cs,eps,ee,sig
    real*8 blamda1,blamda2,blamda3,blamda1_F,blamda2_F,blamda3_F

    !先计算面上特征值
    do kj = 1,5
        Qf(kj) = (QfL(kj)+QfR(kj))/2
    enddo

    Vn = (Qf(2:4)-VgrdF(:)) .sldj. fxsl(:)
    cc = dsqrt(GAMMA_NS*Qf(5)/Qf(1))    !音速
    blamda1 = Vn
    blamda2 = Vn+cc
    blamda3 = Vn-cc

    !计算左/右侧的通量值之和
    eps = 1.e-6; sig = -1; flux(:) = 0
    do k = 1,2
        sig = -sig      !符号
        if(k == 1) Qf(:) = QfL(:)
        if(k == 2) Qf(:) = QfR(:)

        !对特征值进行微量修正,改善特征值为零处的连续性
        blamda1_F = (blamda1+sig*(dsqrt(blamda1*blamda1+eps*eps)))/2.
        blamda2_F = (blamda2+sig*(dsqrt(blamda2*blamda2+eps*eps)))/2.
        blamda3_F = (blamda3+sig*(dsqrt(blamda3*blamda3+eps*eps)))/2.

        V2 = (.yspfh. Qf(2:4))/2    !中间变量
        Vn = (Qf(2:4)-VgrdF(:)) .sldj. fxsl(:)
        Tf = GAMMA_NS*Qf(5)/Qf(1)
        cc = dsqrt(Tf)
        Hf = Tf/(GAMMA_NS-1)+V2	        !侧面上总焓值

        cs = blamda1_F*Qf(1)*(GAMMA_NS-1.)/GAMMA_NS   !中间变量
        flux(1) = flux(1)+cs
        do kj = 2,4
            flux(kj) = flux(kj)+cs*Qf(kj)
        enddo
        flux(5) = flux(5)+cs*V2

        cs = blamda2_F*Qf(1)/GAMMA_NS/2   !中间变量
        flux(1) = flux(1)+cs
        do kj = 2,4
            flux(kj) = flux(kj)+cs*(Qf(kj)+cc*fxsl(kj))
        enddo
        flux(5) = flux(5)+cs*(Hf+cc*Vn)

        cs = blamda3_F*Qf(1)/GAMMA_NS/2   !中间变量
        flux(1) = flux(1)+cs
        do kj = 2,4
            flux(kj) = flux(kj)+cs*(Qf(kj)-cc*fxsl(kj))
        enddo
        flux(5) = flux(5)+cs*(Hf-cc*Vn)
    enddo
    end subroutine Steger_Warming



    !Hanel修正后的Van Leer的FVS格式,输入QfL和QfR,输出flux
    subroutine VanLeer_Hanel(fxsl,QfL,QfR,VgrdF,flux)
    use MODULE_CFD
    implicit none
    real*8, intent (in) ::  fxsl(2:4),QfL(5),QfR(5),VgrdF(2:4)  !定义变量
    real*8 flux(5)
    real*8 yi,cBar_L,cBar_R,Ma_L,Ma_R,Mz_L,Pz_L,Mf_R,Pf_R,PF,MFz_L,MFf_R
    real*8 Vn_L,Vn_R,TL,TR,HfL,HfR
    integer kj

    yi = dble(1)     !为1的常数

    Vn_L = (QfL(2:4)-VgrdF(:)) .sldj. fxsl(:); Vn_R = (QfR(2:4)-VgrdF(:)) .sldj. fxsl(:)	                !侧面上速度在法向的投影
    TL = GAMMA_NS*QfL(5)/QfL(1); TR = GAMMA_NS*QfR(5)/QfR(1)
    HfL = TL/(GAMMA_NS-yi)+(.yspfh. QfL(2:4))/2; HfR = TR/(GAMMA_NS-yi)+(.yspfh. QfR(2:4))/2  !侧面上总焓值
    cBar_L = dsqrt(TL); cBar_R = dsqrt(TR)

    Ma_L = Vn_L/cBar_L 				         !左侧面上的当地马赫数
    if(Ma_L >= yi) then
        Mz_L = Ma_L; Pz_L = QfL(5)
    elseif(Ma_L <= -yi) then
        Mz_L = 0.; Pz_L = 0.
    else
        Mz_L = (Ma_L+yi)*(Ma_L+yi)/4.; Pz_L = QfL(5)*(Ma_L+yi)*(Ma_L+yi)*(2.-Ma_L)/4.
    endif

    Ma_R = Vn_R/cBar_R 				         !右侧面上的当地马赫数
    if(Ma_R >= yi) then
        Mf_R = 0.; Pf_R = 0.
    elseif(Ma_R <= -yi) then
        Mf_R = Ma_R; Pf_R = QfR(5)
    else
        Mf_R = -(Ma_R-yi)*(Ma_R-yi)/4.; Pf_R = QfR(5)*(Ma_R-yi)*(Ma_R-yi)*(2.+Ma_R)/4.      !王兰书中有错误
    endif

    PF = Pz_L+Pf_R
    MFz_L = Mz_L; MFf_R = Mf_R

    !Van Leer格式的无粘通量
    flux(1) = MFz_L*cBar_L*QfL(1)+MFf_R*cBar_R*QfR(1)
    do kj = 2,4
        flux(kj) = MFz_L*cBar_L*QfL(1)*QfL(kj)+MFf_R*cBar_R*QfR(1)*QfR(kj)+PF*fxsl(kj)
    enddo
    flux(5) = MFz_L*cBar_L*QfL(1)*HfL+MFf_R*cBar_R*QfR(1)*HfR+PF*(VgrdF(:) .sldj. fxsl(:))
    end subroutine VanLeer_Hanel



    !AUSM+/AUSM+_up/AUSMPW格式,输入QfL和QfR,输出flux
    subroutine AUSM(fxsl,QfL,QfR,VgrdF,flux)
    use MODULE_CFD
    implicit none
    real*8, intent (in) ::  fxsl(2:4),QfL(5),QfR(5),VgrdF(2:4)  !定义变量
    real*8 flux(5)
    real*8 yi,Hfn,cStar,ccF,bMT,bM0,FA,Alpha,beta,bKP,bKU,Sigma,wp_LR
    real*8 Vn_L,Vn_R,V2_L,V2_R,Ma_L,Ma_R,Mz_L,Pz_L,Mf_R,Pf_R,MaF,PF
    real*8 HfL,HfR,cStar_L,cStar_R,cBar_L,cBar_R,MFz_L,MFf_R,f_L,f_R
    integer mf,kj

    mf = 3             !中间音速的计算方法,王兰博士论文:1-3
    yi = dble(1)     !为1的常数

    HfL = GAMMA_NS*QfL(5)/(GAMMA_NS-yi)/QfL(1)+(.yspfh. QfL(2:4))/2                 !侧面上总焓值
    HfR = GAMMA_NS*QfR(5)/(GAMMA_NS-yi)/QfR(1)+(.yspfh. QfR(2:4))/2
    Vn_L = (QfL(2:4)-VgrdF(:)) .sldj. fxsl(:); Vn_R = (QfR(2:4)-VgrdF(:)) .sldj. fxsl(:)  !侧面上速度在法向的投影

    !计算中间音速
    if(mf == 1) then
        V2_L = .yspfh. (QfL(2:4)-VgrdF(:)); V2_R = .yspfh. (QfR(2:4)-VgrdF(:))
        Hfn = (HfL-V2_L/2+0.5d0*Vn_L*Vn_L+HfR-V2_R/2+0.5d0*Vn_R*Vn_R)/2
        cStar = dsqrt(2*(GAMMA_NS-yi)*Hfn/(GAMMA_NS+yi))	                                !面上临界音速
        if(Vn_L+Vn_R > 0) ccF = cStar*cStar/(dmax1(Vn_L,cStar))                            !可以捕捉斜激波，消除格式的膨胀波解
        if(Vn_L+Vn_R <= 0) ccF = cStar*cStar/(dmax1(Vn_R,cStar))

    elseif(mf == 2) then
        cStar = dsqrt((GAMMA_NS-yi)*(HfL+HfR)/(GAMMA_NS+yi))                             !20120302 侧面上临界音速
        cBar_L = cStar*cStar/(dmax1(dabs(Vn_L),cStar)); cBar_R = cStar*cStar/(dmax1(dabs(Vn_R),cStar)) !20120302 2006文献
        ccF = dmin1(cBar_L,cBar_R)		            !捕捉正激波的精度较高

    else
        cBar_L = dsqrt(GAMMA_NS*QfL(5)/QfL(1)); cBar_R = dsqrt(GAMMA_NS*QfR(5)/QfR(1))
        ccF = (cBar_L+cBar_R)/2.		                    !算术平均，稳定性最好，耗散较大
    endif

    if(YFGSLX < 32) then                                   !AUSM+/AUSM+_up格式
        if(YFGSLX == 30) then
            FA = yi
        else
            bMT = ((.yspfh. QfR(2:4))+(.yspfh. QfL(2:4)))/(2*ccF*ccF)
            bM0 = dmin1(yi,dmax1(bMT,LLMHS*LLMHS)); bM0 = dsqrt(bM0)
            FA = bM0*(2-bM0)
        endif

        Alpha = 3*(-4+5*FA*FA)/16			            !20120302 按照Liu的建议来取,2006文献
        !Alpha = 3*(-4+5*FA)/16			                !按照Liu的建议来取,Wang
        beta = 0.125                                              !-1/16<beta<1/2, 按照Liu的建议来取
    elseif(YFGSLX == 32) then                         !AUSMPW+格式

        Alpha = 0 
        beta = 0
    endif

    Ma_L = Vn_L/ccF                                           !左侧面上的当地马赫数
    if(dabs(Ma_L) >= yi)then				                !左侧面上取Ma+和P+
        Mz_L = (Ma_L+dabs(Ma_L))/2
        Pz_L = (yi+dsign(yi,Ma_L))/2
    else
        Mz_L = (Ma_L+yi)*(Ma_L+yi)/4+beta*(Ma_L*Ma_L-yi)*(Ma_L*Ma_L-yi)
        Pz_L = (Ma_L+yi)*(Ma_L+yi)*(2-Ma_L)/4+Alpha*Ma_L*(Ma_L*Ma_L-yi)*(Ma_L*Ma_L-yi)
    endif

    Ma_R = Vn_R/ccF
    if(dabs(Ma_R) >= yi)then				                !右侧面上取Ma-和P-
        Mf_R = (Ma_R-dabs(Ma_R))/2
        Pf_R = (yi-dsign(yi,Ma_R))/2
    else
        Mf_R = -(Ma_R-yi)*(Ma_R-yi)/4-beta*(Ma_R*Ma_R-yi)*(Ma_R*Ma_R-yi)
        Pf_R = (Ma_R-yi)*(Ma_R-yi)*(2+Ma_R)/4-Alpha*Ma_R*(Ma_R*Ma_R-yi)*(Ma_R*Ma_R-yi)
    endif

    MaF = Mz_L+Mf_R						                    !面上的马赫数
    PF = Pz_L*QfL(5)+Pf_R*QfR(5)                    !面上的压力

    if(YFGSLX < 32) then                                   !AUSM+/AUSM+_up格式
        if(YFGSLX == 31) then
            bKP = 0.25; bKU = 0.75; Sigma = yi    !按照Liu的建议来取
            PF = PF-bKU*Pz_L*Pf_R*(QfL(1)+QfR(1))*FA*ccF*(Vn_R-Vn_L)
            MaF = MaF-bKP/FA*(dmax1(yi-Sigma*bMT,dble(0)))*2*(QfR(5)-QfL(5))/(QfR(1)+QfL(1))/ccF/ccF !20120302 2006文献
            !MaF = MaF-bKP/FA*(dmax1(yi-Sigma*bMT,dble(0)))*(QfR(5)-QfL(5))/(QfR(5)+QfL(5)) !Wang
        endif
        MFz_L = (MaF+dabs(MaF))/2; MFf_R = (MaF-dabs(MaF))/2

    elseif(YFGSLX == 32) then                         !AUSMPW+格式
        wp_LR = dmin1(QfL(5)/QfR(5),QfR(5)/QfL(5))
        wp_LR = yi-wp_LR*wp_LR*wp_LR
        f_L = 0; f_R = 0
        if(dabs(Ma_L) <= yi) f_L = QfL(5)/PF-yi
        if(dabs(Ma_R) <= yi) f_R = QfR(5)/PF-yi

        if(MaF >= 0) then   !不同方向
            MFz_L = Mz_L+Mf_R*((yi-wp_LR)*(yi+f_R)-f_L)
            MFf_R = Mf_R*wp_LR*(yi+f_R)
        else
            MFz_L = Mz_L*wp_LR*(yi+f_L)
            MFf_R = Mf_R+Mz_L*((yi-wp_LR)*(yi+f_L)-f_R)
        endif
    endif

    !AUSM类格式的无粘通量
    flux(1) = ccF*(MFz_L*QfL(1)+MFf_R*QfR(1))
    do kj = 2,4
        flux(kj) = ccF*(MFz_L*QfL(1)*QfL(kj)+MFf_R*QfR(1)*QfR(kj))+PF*fxsl(kj)
    enddo
    flux(5) = ccF*(MFz_L*QfL(1)*HfL+MFf_R*QfR(1)*HfR)+PF*(VgrdF(:) .sldj. fxsl(:))
    end subroutine AUSM




    !HLL类格式,输入QfL和QfR,输出flux
    subroutine HLLE(fxsl,QfL,QfR,VgrdF,flux)
    use MODULE_CFD
    implicit none
    real*8, intent (in) ::  fxsl(2:4),QfL(5),QfR(5),VgrdF(2:4)  !定义变量
    real*8 flux(5),Qf(5)
    integer k,kj
    real*8 fctr,cc,V2,Vn,ss
    real*8 SL,SR,Sf,Sz,HfL,HfR,Hf,Ef,EL,ER
    real*8 blamda1,blamda2,blamda3

    !先计算面上特征值
    HfL = GAMMA_NS*QfL(5)/(GAMMA_NS-1.)/QfL(1)+(.yspfh. QfL(2:4))/2	   !左侧面上总焓值
    HfR = GAMMA_NS*QfR(5)/(GAMMA_NS-1.)/QfR(1)+(.yspfh. QfR(2:4))/2

    fctr = dsqrt(QfR(1)/QfL(1))        !采用Roe平均计算面上的值
    Qf(1) = dsqrt(QfL(1)*QfR(1))
    do kj = 2,5
        Qf(kj) = (QfL(kj)+QfR(kj)*fctr)/(1+fctr)
    enddo
    Hf = (HfL+HfR*fctr)/(1+fctr)

    V2 = (.yspfh. Qf(2:4))/2    !中间变量
    Vn = (Qf(2:4)-VgrdF(:)) .sldj. fxsl(:)
    cc = dsqrt((GAMMA_NS-1)*(Hf-V2))
    blamda1 = Vn
    blamda2 = Vn+cc
    blamda3 = Vn-cc

    !左右最大波速
    Vn = (QfL(2:4)-VgrdF(:)) .sldj. fxsl(:) !左
    cc = dsqrt(GAMMA_NS*QfL(5)/QfL(1))
    SL = dmin1(blamda3,Vn-cc)

    Vn = (QfR(2:4)-VgrdF(:)) .sldj. fxsl(:) !右
    cc = dsqrt(GAMMA_NS*QfR(5)/QfR(1))
    SR = dmax1(blamda2,Vn+cc)

    Sf = dmin1(SL,dble(0))
    Sz = dmax1(SR,dble(0))

    !计算HLLE通量
    flux(:) = 0 
    do k = 1,2
        if(k == 1) ss = Sz; if(k == 2) ss = -Sf
        if(k == 1) Qf(:) = QfL(:); if(k == 2) Qf(:) = QfR(:)

        Ef = Qf(5)/(GAMMA_NS-1)+Qf(1)*(.yspfh. Qf(2:4))/2   !能量
        Vn = (Qf(2:4)-VgrdF(:)) .sldj. fxsl(:)

        flux(1) = flux(1)+ss*Qf(1)*Vn   !通量
        do kj = 2,4
            flux(kj) = flux(kj)+ss*Qf(1)*Vn*Qf(kj)+ss*Qf(5)*fxsl(kj)
        enddo
        flux(5) = flux(5)+ss*(Ef+Qf(5))*Vn+ss*Qf(5)*(VgrdF(:) .sldj. fxsl(:))
    enddo

    !转换为守恒变量
    EL = QfL(5)/(GAMMA_NS-1)+QfL(1)*(.yspfh. QfL(2:4))/2
    ER = QfR(5)/(GAMMA_NS-1)+QfR(1)*(.yspfh. QfR(2:4))/2
    flux(1) = (flux(1)-Sz*Sf*(QfL(1)-QfR(1)))/(Sz-Sf)
    do kj = 2,4
        flux(kj) = (flux(kj)-Sz*Sf*(QfL(1)*QfL(kj)-QfR(1)*QfR(kj)))/(Sz-Sf)
    enddo
    flux(5) = (flux(5)-Sz*Sf*(EL-ER))/(Sz-Sf)
    end subroutine HLLE


    
    !补充阎超教授的E-Ausm格式(目前尝试结果比较失败)
    subroutine E_Ausm(fxsl,QfL,QfR,VgrdF,flux)
    use MODULE_CFD
    implicit none
    real*8, intent (in) ::  fxsl(2:4),QfL(5),QfR(5),VgrdF(2:4)  !定义变量
    real*8 flux(5)
    real*8 yi,Hfn,cStar,ccF,bMT,bM0,FA,Alpha,beta,bKP,bKU,Sigma,wp_LR
    real*8 Vn_L,Vn_R,V2_L,V2_R,Ma_L,Ma_R,Mz_L,Pz_L,Mf_R,Pf_R,MaF,PF
    real*8 HfL,HfR,cStar_L,cStar_R,cBar_L,cBar_R,MFz_L,MFf_R,f_L,f_R
    integer mf,kj
    real*8 EL,ER,PU,PUL,PUR

    mf = 3             !中间音速的计算方法,王兰博士论文:1-3
    yi = dble(1)     !为1的常数

    HfL = GAMMA_NS*QfL(5)/(GAMMA_NS-yi)/QfL(1)+(.yspfh. QfL(2:4))/2                 !侧面上总焓值
    HfR = GAMMA_NS*QfR(5)/(GAMMA_NS-yi)/QfR(1)+(.yspfh. QfR(2:4))/2
    EL=QfL(5)/(GAMMA_NS-yi)/QfL(1)+(.yspfh. QfL(2:4))/2
    ER=QfR(5)/(GAMMA_NS-yi)/QfR(1)+(.yspfh. QfR(2:4))/2
    Vn_L = (QfL(2:4)-VgrdF(:)) .sldj. fxsl(:); Vn_R = (QfR(2:4)-VgrdF(:)) .sldj. fxsl(:)  !侧面上速度在法向的投影

    !计算中间音速***************************************************************
    if(mf == 1) then
        V2_L = .yspfh. (QfL(2:4)-VgrdF(:)); V2_R = .yspfh. (QfR(2:4)-VgrdF(:))
        Hfn = (HfL-V2_L/2+HfR-V2_R/2)/2
        cStar = dsqrt(2*(GAMMA_NS-yi)*Hfn/(GAMMA_NS+yi))	                                !面上临界音速
        if(Vn_L+Vn_R > 0) ccF = cStar*cStar/(dmax1(Vn_L,cStar))                            !可以捕捉斜激波，消除格式的膨胀波解
        if(Vn_L+Vn_R <= 0) ccF = cStar*cStar/(dmax1(Vn_R,cStar))

    elseif(mf == 2) then
        cStar = dsqrt((GAMMA_NS-yi)*(HfL+HfR)/(GAMMA_NS+yi))                             !20120302 侧面上临界音速
        cBar_L = cStar*cStar/(dmax1(dabs(Vn_L),cStar)); cBar_R = cStar*cStar/(dmax1(dabs(Vn_R),cStar)) !20120302 2006文献
        ccF = dmin1(cBar_L,cBar_R)		            !捕捉正激波的精度较高
    else
        cBar_L = dsqrt(GAMMA_NS*QfL(5)/QfL(1)); cBar_R = dsqrt(GAMMA_NS*QfR(5)/QfR(1))
        ccF = (cBar_L+cBar_R)/2.		                    !算术平均，稳定性最好，耗散较大
    endif

    !计算M，p中的重要参数***************************************************************
    if(YFGSLX < 35) then                                !E-AUSM+
        if(YFGSLX == 33) then
            FA = yi
        else
            bMT = ((.yspfh. QfR(2:4))+(.yspfh. QfL(2:4)))/(2*ccF*ccF)
            bM0 = dmin1(yi,dmax1(bMT,LLMHS*LLMHS)); bM0 = dsqrt(bM0)
            FA = bM0*(2-bM0)
        endif

        Alpha = 3*(-4+5*FA*FA)/16			            !20120302 按照Liu的建议来取,2006文献
        !Alpha = 3*(-4+5*FA)/16			                !按照Liu的建议来取,Wang
        beta = 0.125                                              !-1/16<beta<1/2, 按照Liu的建议来取
    elseif(YFGSLX == 35) then                         !AUSMPW+格式

        Alpha = 0 
        beta = 0
    endif

   !计算MaL和MaR，PL和PR ***************************************************************
    Ma_L = Vn_L/ccF                                           !左侧面上的当地马赫数
    if(dabs(Ma_L) >= yi)then				                !左侧面上取Ma+和P+
        Mz_L = (Ma_L+dabs(Ma_L))/2
        Pz_L = (yi+dsign(yi,Ma_L))/2
    else
        Mz_L = (Ma_L+yi)*(Ma_L+yi)/4+beta*(Ma_L*Ma_L-yi)*(Ma_L*Ma_L-yi)
        Pz_L = (Ma_L+yi)*(Ma_L+yi)*(2-Ma_L)/4+Alpha*Ma_L*(Ma_L*Ma_L-yi)*(Ma_L*Ma_L-yi)
    endif

    Ma_R = Vn_R/ccF
    if(dabs(Ma_R) >= yi)then				                !右侧面上取Ma-和P-
        Mf_R = (Ma_R-dabs(Ma_R))/2
        Pf_R = (yi-dsign(yi,Ma_R))/2
    else
        Mf_R = -(Ma_R-yi)*(Ma_R-yi)/4-beta*(Ma_R*Ma_R-yi)*(Ma_R*Ma_R-yi)
        Pf_R = (Ma_R-yi)*(Ma_R-yi)*(2+Ma_R)/4-Alpha*Ma_R*(Ma_R*Ma_R-yi)*(Ma_R*Ma_R-yi)
    endif

    MaF = Mz_L+Mf_R						                    !面上的马赫数
    PF = Pz_L*QfL(5)+Pf_R*QfR(5)                    !面上的压力

    
    !Ausm+up和AUSMPW的补充***************************************************************
    if(YFGSLX < 35) then                                   !AUSM+/AUSM+_up格式
        if(YFGSLX == 34) then
            bKP = 0.25; bKU = 0.75; Sigma = yi    !按照Liu的建议来取
            PF = PF-bKU*Pz_L*Pf_R*(QfL(1)+QfR(1))*FA*ccF*(Vn_R-Vn_L)
            MaF = MaF-bKP/FA*(dmax1(yi-Sigma*bMT,dble(0)))*2*(QfR(5)-QfL(5))/(QfR(1)+QfL(1))/ccF/ccF !20120302 2006文献
            !MaF = MaF-bKP/FA*(dmax1(yi-Sigma*bMT,dble(0)))*(QfR(5)-QfL(5))/(QfR(5)+QfL(5)) !Wang
        endif
        MFz_L = (MaF+dabs(MaF))/2; MFf_R = (MaF-dabs(MaF))/2

    elseif(YFGSLX == 35) then                         !AUSMPW+格式
        wp_LR = dmin1(QfL(5)/QfR(5),QfR(5)/QfL(5))
        wp_LR = yi-wp_LR*wp_LR*wp_LR

        if(dabs(Ma_L) <= yi) then
            f_L = QfL(5)/PF-yi
        else
            f_L=0.d0
        endif
        if(dabs(Ma_R) <= yi) then
            f_R = QfR(5)/PF-yi
        else
            f_R=0.d0
        endif

        if(MaF >= 0) then   !不同方向
            MFz_L = Mz_L+Mf_R*((yi-wp_LR)*(yi+f_R)-f_L)
            MFf_R = Mf_R*wp_LR*(yi+f_R)
        else
            MFz_L = Mz_L*wp_LR*(yi+f_L)
            MFf_R = Mf_R+Mz_L*((yi-wp_LR)*(yi+f_L)-f_R)
        endif
    endif

    !计算P-velocity这一通量***************************************************************
    if(Ma_L>=1.d0)then
        PUL=0.d0
    elseif(Ma_L<1.d0.and.Ma_L>-1.d0)then
        PUL=0.5d0*(MFz_L*ccF-ccF)
    else
        PUL=MFz_L*ccF
    endif
    
    if(Ma_R>=1.d0)then
        PUR=MFf_R*ccF
    elseif(Ma_R<1.d0.and.Ma_R>-1.d0)then
        PUR=0.5d0*(MFf_R*ccF+ccF)
    else
        PUR=0.d0
    endif

    PU=PUL+PUR
    !final：E-AUSM类格式的无粘通量************************************************************
    flux(1) = ccF*(MFz_L*QfL(1)+MFf_R*QfR(1))
    do kj = 2,4
        flux(kj) = ccF*(MFz_L*QfL(1)*QfL(kj)+MFf_R*QfR(1)*QfR(kj))+PF*fxsl(kj)
    enddo
    flux(5) = ccF*(MFz_L*QfL(1)*EL+MFf_R*QfR(1)*ER)+PU+PF*(VgrdF(:) .sldj. fxsl(:))
    
    end subroutine E_AUSM
    
    
        !zcx添加尝试，参考(王兰的博士论文,有很大错误，直接被坑了，后参考聂春生的和liou的文章，得到较为正确的格式）
    subroutine AUSMDV(fxsl,QfL,QfR,VgrdF,flux)
    use MODULE_CFD
    implicit none
    
    !定义变量****************************************************************************
    real*8, intent (in) ::  fxsl(2:4),QfL(5),QfR(5),VgrdF(2:4)  !输入变量
    real*8 flux(5)
    real*8 flux_moment_AUSMD(2:4),flux_moment_AUSMV(2:4)   !两格式分别构造不同的动量通量
    real*8 HL,HR
    real*8 yi
    integer::i,kj
    real*8 aL,aR,Cm,MaL,MaR,VnL,VnR,alphaL,alphaR       !左右音速，冻结音速，左右马赫数，侧面上左右速度在法向的投影
    real*8 VnL_z,VnR_f,Rho_Vn                    !构造AUSMD格式的关键参数
    real*8 p,pL_z,pR_f
    real*8 s,K,mini
    
     yi = dble(1)       !为1的常数

    !构造AUSMD格式****************************************************************************
    
    !求Vn---------------------------------------------------------
    aL = dsqrt(GAMMA_NS*QfL(5)/QfL(1));aR = dsqrt(GAMMA_NS*QfR(5)/QfR(1))
    Cm = max(aL,aR)
    VnL = (QfL(2:4)-VgrdF(:)) .sldj. fxsl(:) ; VnR = (QfR(2:4)-VgrdF(:)) .sldj. fxsl(:)  !侧面上速度在法向的投影
    MaL =VnL/Cm; MaR = VnR/Cm
    alphaL=2.d0*QfL(5)*QfR(1)/(QfL(5)*QfR(1)+QfR(5)*QfL(1));alphaR=2.d0*QfR(5)*QfL(1)/(QfL(5)*QfR(1)+QfR(5)*QfL(1))
    
    if(dabs(MaL)<=yi)then
        VnL_z=alphaL*(VnL+Cm)*(VnL+Cm)/(4.d0*Cm)+0.5d0*(yi-alphaL)*(VnL+dabs(VnL))
    else
        VnL_z=0.5d0*(VnL+dabs(VnL))
    endif
    
    if(dabs(MaR)<=yi)then
        VnR_f=-1.d0*alphaR*(VnR-Cm)*(VnR-Cm)/(4.d0*Cm)+0.5d0*(yi-alphaR)*(VnR-dabs(VnR))
    else
        VnR_f=0.5d0*(VnR-dabs(VnR))
    endif
    Rho_Vn=VnL_z*QfL(1)+VnR_f*QfR(1)

    !求p1/2------------------------------------------------------------------
    if(dabs(MaL)<=yi)then
        pL_z=0.25d0*QfL(5)*(VnL/Cm+yi)*(VnL/Cm+yi)*(2.d0-VnL/Cm)
    else
        pL_z=0.5d0*QfL(5)*(VnL+dabs(VnL))/VnL
    endif

    if(dabs(MaR)<=yi)then
        pR_f=0.25d0*QfR(5)*(VnR/Cm-yi)*(VnR/Cm-yi)*(2.d0+VnR/Cm)
    else
        pR_f=0.5d0*QfR(5)*(VnR-dabs(VnR))/VnR
    endif
    p=pL_z+pR_f

    !求出连续和能量方程的通量---------------------------------------------------
    HL = GAMMA_NS*QfL(5)/(GAMMA_NS-yi)/QfL(1)+(.yspfh. QfL(2:4))/2                 !侧面上总焓值
    HR = GAMMA_NS*QfR(5)/(GAMMA_NS-yi)/QfR(1)+(.yspfh. QfR(2:4))/2
    
    flux(1) = Rho_Vn
    flux(5) =0.5d0*( Rho_Vn*(HL+HR)+ dabs(Rho_Vn)*(HL-HR) ) + p*(VgrdF(:) .sldj. fxsl(:))
    
    !求出动量方程的通量------------------------------------------------------------
     flux_moment_AUSMD(2:4)=0.5d0* ( Rho_Vn*(QfL(2:4)+QfR(2:4))+ dabs(Rho_Vn)*(QfL(2:4)-QfR(2:4)) ) + p*fxsl(2:4)
     
    !构造AUSMV格式****************************************************************************
     flux_moment_AUSMV(2:4)=VnL_z*QfL(1)*QfL(2:4)+VnR_f*QfR(1)*QfR(2:4)+p*fxsl(2:4)
     
    !最后确定动量通量****************************************************************************
    K=10.0d0
    mini=min(QfR(5),QfL(5))
    s=0.5d0*min(yi,K*dabs(QfR(5)-QfL(5))/mini)
    !s=0.5d0
    flux(2:4)=(0.5d0+s)*flux_moment_AUSMD(2:4)+(0.5d0-s)*flux_moment_AUSMV(2:4)
    
    !防Carbuncle现象****************************************************************************
    if(((VnL-aL>0.d0).and.(VnR-aR<0.d0)).or.((VnL+aL>0.d0).and.(VnR+aR<0.d0)))then
        call VanLeer_Hanel(fxsl,QfL,QfR,VgrdF,flux)
    endif

    !熵修正****************************************************************************
    if(VnL-aL<0.and.VnR-aR>0)then
        flux(1)=flux(1)-0.125d0*((VnR-aR)-(VnL-aL))*(QfR(1)-QfL(1))
        flux(2:4)=flux(2:4)-0.125d0*((VnR-aR)-(VnL-aL))*(QfR(1)*QfR(2:4)-QfL(1)*QfL(2:4))
        flux(5)=flux(5)-0.125d0*((VnR-aR)-(VnL-aL))*(QfR(1)*HR-QfL(1)*HL)
    elseif(VnL+aL<0.and.VnR+aR>0)then
        flux(1)=flux(1)-0.125d0*((VnR+aR)-(VnL+aL))*(QfR(1)-QfL(1))
        flux(2:4)=flux(2:4)-0.125d0*((VnR+aR)-(VnL+aL))*(QfR(1)*QfR(2:4)-QfL(1)*QfL(2:4))
        flux(5)=flux(5)-0.125d0*((VnR+aR)-(VnL+aL))*(QfR(1)*HR-QfL(1)*HL)
    endif
    
    end subroutine AUSMDV