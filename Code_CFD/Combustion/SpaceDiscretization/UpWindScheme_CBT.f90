
    !***********************************************************
    !这一文件 AUSMPW+, 参考王兰博士论文
    !输入参数：面心法向矢量,面左右两侧原始变量,面心网格运动速度
    !输出参数：面无粘通量
    !***********************************************************


    !AUSMPW格式,输入QfL和QfR,输出flux
    subroutine AUSM_CBT(fxsl,QfL,QfR,VgrdF,flux)
    use MODULE_CFD
    use Module_CBT
    use Module_Cmp
    implicit none
    real*8, intent (in) ::  fxsl(2:4),QfL(5+ZFGS),QfR(5+ZFGS),VgrdF(2:4)  !定义变量
    real*8 flux(5+ZFGS)
    real*8 yi,Hfn,cStar,ccF,bMT,bM0,FA,Alpha,beta,bKP,bKU,Sigma,wp_LR
    real*8 Vn_L,Vn_R,V2_L,V2_R,Ma_L,Ma_R,Mz_L,Pz_L,Mf_R,Pf_R,MaF,PF
    real*8 HfL,HfR,cStar_L,cStar_R,cBar_L,cBar_R,MFz_L,MFf_R,f_L,f_R
    real*8 Qf(5+ZFGS,2),Tmp_T,Tmp_h,Tmp_Cp,RhoR(2),Rhoh(2),RhoCp(2),Gammaf(2),cBar(2)
    integer mf,kj,i
    real*8 Gamma
    real*8 detaH     !由于理想气体和真实气体差距，补充的值

    yi = dble(1)       !为1的常数
    detaH=1.4d0*298.d0/(0.4d0*TzGamma*CKWD)

    ! 计算面上的 T h Cp Gamma C
    ! 音速C为冻结音速 
    Qf(:,1) = Qfl(:)
    Qf(:,2) = QfR(:)
    do i = 1,2
        RhoR(i) = Vecdot(Qf(6:5+ZFGS,i),QTCS(1:ZFGS),ZFGS)
        Tmp_T = Qf(5,i)/RhoR(i)
        Rhoh(i)  = 0.d0
        RhoCp(i) = 0.d0
        do kj = 1,ZFGS
            call Enthalpy_calc(kj,Tmp_T,Tmp_h)
            call Cp_calc(kj,Tmp_T,Tmp_Cp)
            Rhoh(i) = Rhoh(i) + Qf(5+kj,i)*Tmp_h
            RhoCp(i) = RhoCp(i) + Qf(5+kj,i)*Tmp_Cp
        enddo
        Gammaf(i) = RhoCp(i)/(RhoCp(i)-RhoR(i))
        cBar(i) = dsqrt(Gammaf(i)*Qf(5,i)/(Qf(1,i)))
    end do

    HfL = Rhoh(1)/QfL(1) + (.yspfh. QfL(2:4))/2 
    HfR = Rhoh(2)/QfR(1) + (.yspfh. QfR(2:4))/2 
    Vn_L = (QfL(2:4)-VgrdF(:)) .sldj. fxsl(:)
    Vn_R = (QfR(2:4)-VgrdF(:)) .sldj. fxsl(:)  !侧面上速度在法向的投影
    
    !if( dabs((gammaf(2)+yi)*Vn_R/gammaf(2)-(gammaf(1)+yi)*Vn_L/gammaf(1))>1e-7 )then
    !    mf = 2
    !else
    !    mf = 3
    !endif
    mf = 3
    
    !计算中间音速
    !zcx修改：加入方法一(这里Hfn总是出现负数？？？？？？？？)
    if(mf == 1) then
        Hfn =0.5d0* (Rhoh(1)/QfL(1) + 0.5d0*Vn_L**2 + Rhoh(2)/QfR(1) + 0.5d0*Vn_R**2+2.d0*detaH)
        Gamma=((gammaf(1)-yi)*Vn_R/gammaf(1)-(gammaf(2)-yi)*Vn_L/gammaf(2)) / &
        ((gammaf(2)+yi)*Vn_R/gammaf(2)-(gammaf(1)+yi)*Vn_L/gammaf(1))
        cStar = dsqrt(2.d0*Hfn* dabs(Gamma) )	                                !面上临界音速
        if(Vn_L+Vn_R > 0) ccF = cStar*cStar/(dmax1(dabs(Vn_L),cStar))                            !可以捕捉斜激波，消除格式的膨胀波解
        if(Vn_L+Vn_R <= 0) ccF = cStar*cStar/(dmax1(dabs(Vn_R),cStar))

        !zcx修改：加入方法二(基本不可用)
    elseif(mf == 2) then
        !cStar = dsqrt((GAMMA-yi)*(HfL+HfR)/(GAMMA+yi))                             !20120302 侧面上临界音速
        !Gamma=((gammaf(1)-yi)*Vn_R/gammaf(1)-(gammaf(2)-yi)*Vn_L/gammaf(2)) / &
        !((gammaf(2)+yi)*Vn_R/gammaf(2)-(gammaf(1)+yi)*Vn_L/gammaf(1))
        Gamma=((gammaf(1)-yi)*dabs(Vn_R)/gammaf(1)-(gammaf(2)-yi)*dabs(Vn_L)/gammaf(2)) / &
        ((gammaf(2)+yi)*dabs(Vn_R)/gammaf(2)-(gammaf(1)+yi)*dabs(Vn_L)/gammaf(1))
        cStar = dsqrt( (HfL+HfR+2.d0*detaH)* dabs(Gamma) )                             !面上临界音速
        cBar_L = cStar*cStar/(dmax1(dabs(Vn_L),cStar))
        cBar_R = cStar*cStar/(dmax1(dabs(Vn_R),cStar)) !20120302 2006文献
        ccF = dmin1(cBar_L,cBar_R)		            !捕捉正激波的精度较高
        
    else
        ccF = (cBar(1)+cBar(2))/2.		                    !算术平均，稳定性最好，耗散较大
    endif


    if(YFGSLX < 32) then                                   !添加Ausm+和Ausm+up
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
        
    elseif(YFGSLX == 32) then                               !AUSMPW+格式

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

    if(YFGSLX < 32) then                                   !!尚不支持其它格式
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

    !AUSM类格式的无粘通量
    flux(1) = ccF*(MFz_L*QfL(1)+MFf_R*QfR(1))
    do kj = 2,4
        flux(kj) = ccF*(MFz_L*QfL(1)*QfL(kj)+MFf_R*QfR(1)*QfR(kj))+PF*fxsl(kj)
    enddo
    flux(5) = ccF*(MFz_L*QfL(1)*HfL+MFf_R*QfR(1)*HfR)+PF*(VgrdF(:) .sldj. fxsl(:))
    do kj = 6,5+ZFGS
        flux(kj) = ccF*(MFz_L*QfL(kj)+MFf_R*QfR(kj))
    end do

    end subroutine 


    !Hanel修正后的Van Leer的FVS格式,输入QfL和QfR,输出flux
    subroutine VanLeer_Hanel_CBT(fxsl,QfL,QfR,VgrdF,flux)
    use Module_CBT
    use MODULE_CFD
    use Module_Cmp
    implicit none
    real*8, intent (in) ::  fxsl(2:4),QfL(5+ZFGS),QfR(5+ZFGS),VgrdF(2:4)  !定义变量
    real*8 flux(5+ZFGS)
    real*8 yi,Ma_L,Ma_R,Mz_L,Pz_L,Mf_R,Pf_R,PF,MFz_L,MFf_R
    real*8 Vn_L,Vn_R,HfL,HfR
    real*8 Qf(5+ZFGS,2),Tmp_T,Tmp_h,Tmp_Cp,RhoR(2),Rhoh(2),RhoCp(2),Gammaf(2),cBar(2)
    integer kj,i

    yi = dble(1)     !为1的常数

    Qf(:,1) = Qfl(:)
    Qf(:,2) = QfR(:)
    do i = 1,2
        RhoR(i) = Vecdot(Qf(6:5+ZFGS,i),QTCS(1:ZFGS),ZFGS)
        Tmp_T = Qf(5,i)/RhoR(i)
        Rhoh(i)  = 0.d0
        RhoCp(i) = 0.d0
        do kj = 1,ZFGS
            call Enthalpy_calc(kj,Tmp_T,Tmp_h)
            call Cp_calc(kj,Tmp_T,Tmp_Cp)
            Rhoh(i)  = Rhoh(i) + Qf(5+kj,i)*Tmp_h
            RhoCp(i) = RhoCp(i) + Qf(5+kj,i)*Tmp_Cp
        enddo
        Gammaf(i) = RhoCp(i)/(RhoCp(i)-RhoR(i))
        cBar(i) = dsqrt(Gammaf(i)*Qf(5,i)/(Qf(1,i)))
    end do

    HfL = Rhoh(1)/QfL(1) + (.yspfh. QfL(2:4))/2 
    HfR = Rhoh(2)/QfR(1) + (.yspfh. QfR(2:4))/2 
    Vn_L = (QfL(2:4)-VgrdF(:)) .sldj. fxsl(:)
    Vn_R = (QfR(2:4)-VgrdF(:)) .sldj. fxsl(:)	                                            !侧面上速度在法向的投影

    Ma_L = Vn_L/cBar(1) 				                                                    !左侧面上的当地马赫数
    if(Ma_L >= yi) then
        Mz_L = Ma_L; Pz_L = QfL(5)
    elseif(Ma_L <= -yi) then
        Mz_L = 0.; Pz_L = 0.
    else
        Mz_L = (Ma_L+yi)*(Ma_L+yi)/4.; Pz_L = QfL(5)*(Ma_L+yi)*(Ma_L+yi)*(2.-Ma_L)/4.
    endif

    Ma_R = Vn_R/cBar(2) 				                                                    !右侧面上的当地马赫数
    if(Ma_R >= yi) then
        Mf_R = 0.; Pf_R = 0.
    elseif(Ma_R <= -yi) then
        Mf_R = Ma_R; Pf_R = QfR(5)
    else
        Mf_R = -(Ma_R-yi)*(Ma_R-yi)/4.; Pf_R = QfR(5)*(Ma_R-yi)*(Ma_R-yi)*(2.+Ma_R)/4.      !王兰书中有错误
    endif

    PF    = Pz_L+Pf_R
    MFz_L = Mz_L
    MFf_R = Mf_R

    !Van Leer格式的无粘通量
    flux(1) = MFz_L*cBar(1)*QfL(1)+MFf_R*cBar(2)*QfR(1)
    do kj = 2,4
        flux(kj) = MFz_L*cBar(1)*QfL(1)*QfL(kj)+MFf_R*cBar(2)*QfR(1)*QfR(kj)+PF*fxsl(kj)
    enddo
    flux(5) = MFz_L*cBar(1)*QfL(1)*HfL+MFf_R*cBar(2)*QfR(1)*HfR+PF*(VgrdF(:) .sldj. fxsl(:))

    do kj = 6,5+ZFGS
        flux(kj) = MFz_L*cBar(1)*QfL(kj)+MFf_R*cBar(2)*QfR(kj)
    end do

    end subroutine VanLeer_Hanel_CBT

    
    !!zcx添加尝试，参考(王兰的博士论文,有很大错误，直接被坑了，后参考聂春生的和liou的文章，得到较为正确的格式）
    !subroutine AUSMDV_CBT(fxsl,QfL,QfR,VgrdF,flux)
    !use MODULE_CFD
    !use Module_Cmp
    !use Module_CBT
    !implicit none
    !
    !!定义变量****************************************************************************
    !real*8, intent (in) ::  fxsl(2:4),QfL(5),QfR(5),VgrdF(2:4)  !输入变量
    !real*8 flux(5)
    !real*8 flux_moment_AUSMD(2:4),flux_moment_AUSMV(2:4)   !两格式分别构造不同的动量通量
    !real*8 HL,HR
    !real*8 yi
    !integer::i,kj
    !real*8 aL,aR,Cm,MaL,MaR,VnL,VnR,alphaL,alphaR       !左右音速，冻结音速，左右马赫数，侧面上左右速度在法向的投影
    !real*8 VnL_z,VnR_f,Rho_Vn                    !构造AUSMD格式的关键参数
    !real*8 p,pL_z,pR_f
    !real*8 s,K,mini
    !real*8 Qf(5+ZFGS,2),Tmp_T,Tmp_h,Tmp_Cp,RhoR(2),Rhoh(2),RhoCp(2),Gammaf(2),cBar(2) !真实气体需要的参数
    !
    !
    ! !真实气体需要的参数****************************************************************************
    ! yi = dble(1)       !为1的常数
    !
    ! Qf(:,1) = QfL(:)
    ! Qf(:,2) = QfR(:)
    ! do i = 1,2
    !     RhoR(i) = Vecdot(Qf(6:5+ZFGS,i),QTCS(1:ZFGS),ZFGS)
    !     Tmp_T = Qf(5,i)/RhoR(i)
    !     Rhoh(i)  = 0.d0
    !     RhoCp(i) = 0.d0
    !     do kj = 1,ZFGS
    !         call Enthalpy_calc(kj,Tmp_T,Tmp_h)
    !         call Cp_calc(kj,Tmp_T,Tmp_Cp)
    !         Rhoh(i) = Rhoh(i) + Qf(5+kj,i)*Tmp_h
    !         RhoCp(i) = RhoCp(i) + Qf(5+kj,i)*Tmp_Cp
    !     enddo
    !     Gammaf(i) = RhoCp(i)/(RhoCp(i)-RhoR(i))
    !     cBar(i) = dsqrt(Gammaf(i)*Qf(5,i)/(Qf(1,i)))
    ! end do
    !
    !!构造AUSMD格式****************************************************************************
    !
    !!求Vn---------------------------------------------------------
    !aL = dsqrt(GAMMAf(1)*QfL(5)/QfL(1));aR = dsqrt(GAMMAf(2)*QfR(5)/QfR(1))
    !Cm = max(aL,aR)
    !VnL = (QfL(2:4)-VgrdF(:)) .sldj. fxsl(:) ; VnR = (QfR(2:4)-VgrdF(:)) .sldj. fxsl(:)  !侧面上速度在法向的投影
    !MaL =VnL/Cm; MaR = VnR/Cm
    !alphaL=2.d0*QfL(5)*QfR(1)/(QfL(5)*QfR(1)+QfR(5)*QfL(1));alphaR=2.d0*QfR(5)*QfL(1)/(QfL(5)*QfR(1)+QfR(5)*QfL(1))
    !
    !if(dabs(MaL)<=yi)then
    !    VnL_z=alphaL*(VnL+Cm)*(VnL+Cm)/(4.d0*Cm)+0.5d0*(yi-alphaL)*(VnL+dabs(VnL))
    !else
    !    VnL_z=0.5d0*(VnL+dabs(VnL))
    !endif
    !
    !if(dabs(MaR)<=yi)then
    !    VnR_f=-1.d0*alphaR*(VnR-Cm)*(VnR-Cm)/(4.d0*Cm)+0.5d0*(yi-alphaR)*(VnR-dabs(VnR))
    !else
    !    VnR_f=0.5d0*(VnR-dabs(VnR))
    !endif
    !Rho_Vn=VnL_z*QfL(1)+VnR_f*QfR(1)
    !
    !!求p1/2------------------------------------------------------------------
    !if(dabs(MaL)<=yi)then
    !    pL_z=0.25d0*QfL(5)*(VnL/Cm+yi)*(VnL/Cm+yi)*(2.d0-VnL/Cm)
    !else
    !    pL_z=0.5d0*QfL(5)*(VnL+dabs(VnL))/VnL
    !endif
    !
    !if(dabs(MaR)<=yi)then
    !    pR_f=0.25d0*QfR(5)*(VnR/Cm-yi)*(VnR/Cm-yi)*(2.d0+VnR/Cm)
    !else
    !    pR_f=0.5d0*QfR(5)*(VnR-dabs(VnR))/VnR
    !endif
    !p=pL_z+pR_f
    !
    !!求出连续和能量方程的通量---------------------------------------------------
    !HL = Rhoh(1)/QfL(1) + (.yspfh. QfL(2:4))/2                 !侧面上总焓值
    !HR = Rhoh(2)/QfR(1) + (.yspfh. QfR(2:4))/2
    !
    !
    !flux(1) = Rho_Vn
    !flux(5) =0.5d0*( Rho_Vn*(HL+HR)+ dabs(Rho_Vn)*(HL-HR) ) + p*(VgrdF(:) .sldj. fxsl(:))
    !flux(6:5+ZFGS) =0.5d0*( Rho_Vn*(QfL(6:5+ZFGS)/QfL(1)+QfR(6:5+ZFGS)/QfR(1))+ dabs(Rho_Vn)*(QfL(6:5+ZFGS)/QfL(1)-QfR(6:5+ZFGS)/QfR(1)) )
    !
    !!求出动量方程的通量------------------------------------------------------------
    ! flux_moment_AUSMD(2:4)=0.5d0* ( Rho_Vn*(QfL(2:4)+QfR(2:4))+ dabs(Rho_Vn)*(QfL(2:4)-QfR(2:4)) ) + p*fxsl(2:4)
    ! 
    !!构造AUSMV格式****************************************************************************
    ! flux_moment_AUSMV(2:4)=VnL_z*QfL(1)*QfL(2:4)+VnR_f*QfR(1)*QfR(2:4)+p*fxsl(2:4)
    ! 
    !!最后确定动量通量****************************************************************************
    !K=10.0d0
    !mini=min(QfR(5),QfL(5))
    !s=0.5d0*min(yi,K*dabs(QfR(5)-QfL(5))/mini)
    !!s=0.5d0
    !flux(2:4)=(0.5d0+s)*flux_moment_AUSMD(2:4)+(0.5d0-s)*flux_moment_AUSMV(2:4)
    !
    !!防Carbuncle现象****************************************************************************
    !if(((VnL-aL>0.d0).and.(VnR-aR<0.d0)).or.((VnL+aL>0.d0).and.(VnR+aR<0.d0)))then
    !    call VanLeer_Hanel(fxsl,QfL,QfR,VgrdF,flux)
    !endif
    !
    !!熵修正****************************************************************************
    !if(VnL-aL<0.and.VnR-aR>0)then
    !    flux(1)=flux(1)-0.125d0*((VnR-aR)-(VnL-aL))*(QfR(1)-QfL(1))
    !    flux(2:4)=flux(2:4)-0.125d0*((VnR-aR)-(VnL-aL))*(QfR(1)*QfR(2:4)-QfL(1)*QfL(2:4))
    !    flux(5)=flux(5)-0.125d0*((VnR-aR)-(VnL-aL))*(QfR(1)*HR-QfL(1)*HL)
    !    flux(6:5+ZFGS)=flux(6:5+ZFGS)-0.125d0*((VnR-aR)-(VnL-aL))*(QfR(6:5+ZFGS)-QfL(6:5+ZFGS))
    !elseif(VnL+aL<0.and.VnR+aR>0)then
    !    flux(1)=flux(1)-0.125d0*((VnR+aR)-(VnL+aL))*(QfR(1)-QfL(1))
    !    flux(2:4)=flux(2:4)-0.125d0*((VnR+aR)-(VnL+aL))*(QfR(1)*QfR(2:4)-QfL(1)*QfL(2:4))
    !    flux(5)=flux(5)-0.125d0*((VnR+aR)-(VnL+aL))*(QfR(1)*HR-QfL(1)*HL)
    !    flux(6:5+ZFGS)=flux(6:5+ZFGS)-0.125d0*((VnR+aR)-(VnL+aL))*(QfR(6:5+ZFGS)-QfL(6:5+ZFGS))
    !endif
    !
    !end subroutine AUSMDV_CBT
    !
    
    !!zcx添加尝试，参考（王兰的博士论文，错误太多，改为聂春生和liou的文章）
    subroutine AUSMDV_CBT(fxsl,QfL,QfR,VgrdF,flux)
    use Module_CBT
    use Module_Cmp
    use MODULE_CFD
    implicit none
    
    !定义变量****************************************************************************
    real*8, intent (in) ::  fxsl(2:4),QfL(5+ZFGS),QfR(5+ZFGS),VgrdF(2:4)  !输入变量
    real*8 flux(5+ZFGS)
    real*8 flux_moment_AUSMD(2:4),flux_moment_AUSMV(2:4)   !两格式分别构造不同的动量通量
    real*8 phi_l(5+ZFGS),phi_r(5+ZFGS)  !流场状态参量
    real*8 Qf(5+ZFGS,2),Tmp_T,Tmp_h,Tmp_Cp,RhoR(2),Rhoh(2),RhoCp(2),Gammaf(2),cBar(2) !真实气体需要的参数
    real*8 yi
    integer::i,kj
    real*8 aL,aR,Cm,MaL,MaR,VnL,VnR,alphaL,alphaR       !左右音速，冻结音速，左右马赫数，侧面上左右速度在法向的投影
    real*8 VnL_z,VnR_f,Rho_Vn                    !构造AUSMD格式的关键参数
    real*8 p,pL_z,pR_f
    real*8 s,K,mini
    
    !真实气体需要的参数****************************************************************************
     yi = dble(1)       !为1的常数
    
    Qf(:,1) = QfL(:)
    Qf(:,2) = QfR(:)
    do i = 1,2
        RhoR(i) = Vecdot(Qf(6:5+ZFGS,i),QTCS(1:ZFGS),ZFGS)
        Tmp_T = Qf(5,i)/RhoR(i)
        Rhoh(i)  = 0.d0
        RhoCp(i) = 0.d0
        do kj = 1,ZFGS
            call Enthalpy_calc(kj,Tmp_T,Tmp_h)
            call Cp_calc(kj,Tmp_T,Tmp_Cp)
            Rhoh(i) = Rhoh(i) + Qf(5+kj,i)*Tmp_h
            RhoCp(i) = RhoCp(i) + Qf(5+kj,i)*Tmp_Cp
        enddo
        Gammaf(i) = RhoCp(i)/(RhoCp(i)-RhoR(i))
        cBar(i) = dsqrt(Gammaf(i)*Qf(5,i)/(Qf(1,i)))
    end do
    
    !构造AUSMD格式****************************************************************************
    
    !求Vn---------------------------------------------------------
    aL = dsqrt(Gammaf(1)*QfL(5)/QfL(1));aR = dsqrt(Gammaf(2)*QfR(5)/QfR(1))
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
    phi_l(1)=yi;phi_r(1)=yi
    phi_l(2:4)=QfL(2:4);phi_r(2:4)=QfR(2:4)
    phi_l(5)=Rhoh(1)/QfL(1) + (.yspfh. QfL(2:4))/2 
    phi_r(5) = Rhoh(2)/QfR(1) + (.yspfh. QfR(2:4))/2
    phi_l(6:5+ZFGS)=QfL(6:5+ZFGS)/QfL(1);phi_r(6:5+ZFGS)=QfR(6:5+ZFGS)/QfR(1)
    
    flux(1) = 0.5d0* ( Rho_Vn*(phi_l(1)+phi_r(1))+ dabs(Rho_Vn)*(phi_l(1)-phi_r(1)) )
    flux(5) =0.5d0* (  Rho_Vn*(phi_l(5)+phi_r(5))+ dabs(Rho_Vn)*(phi_l(5)-phi_r(5)) ) + p*(VgrdF(:) .sldj. fxsl(:))
    do kj = 6,5+ZFGS
        flux(kj) =0.5d0*( Rho_Vn*(phi_l(kj)+phi_r(kj))+ dabs(Rho_Vn)*(phi_l(kj)-phi_r(kj)) )
    end do
    
    !求出动量方程的通量------------------------------------------------------------
     flux_moment_AUSMD(2:4)=0.5d0* (Rho_Vn*(phi_l(2:4)+phi_r(2:4))+ dabs(Rho_Vn)*(phi_l(2:4)-phi_r(2:4)) )+p*fxsl(2:4)
     
    !构造AUSMV格式****************************************************************************
     flux_moment_AUSMV(2:4)=VnL_z*QfL(1)*QfL(2:4)+VnR_f*QfR(1)*QfR(2:4)+p*fxsl(2:4)
     
    !最后确定动量通量****************************************************************************
    K=10.0d0
    mini=min(QfR(5),QfL(5))
    s=0.5d0*min(yi,K*dabs(QfR(5)-QfL(5))/mini)
    flux(2:4)=(0.5d0+s)*flux_moment_AUSMD(2:4)+(0.5d0-s)*flux_moment_AUSMV(2:4)
    
    !防Carbuncle现象****************************************************************************
    if(((VnL-aL>0.d0).and.(VnR-aR<0.d0)).or.((VnL+aL>0.d0).and.(VnR+aR<0.d0)))then
        call VanLeer_Hanel_CBT(fxsl,QfL,QfR,VgrdF,flux)
    endif
    
    !熵修正****************************************************************************
    if(VnL-aL<0.and.VnR-aR>0)then
        flux(1:5+ZFGS)=flux(1:5+ZFGS)-0.125d0*((VnR-aR)-(VnL-aL))*(QfR(1)*phi_r(1:5+ZFGS)-QfL(1)*phi_l(1:5+ZFGS))
    elseif(VnL+aL<0.and.VnR+aR>0)then
        flux(1:5+ZFGS)=flux(1:5+ZFGS)-0.125d0*((VnR+aR)-(VnL+aL))* (QfR(1)*phi_r(1:5+ZFGS)-QfL(1)*phi_l(1:5+ZFGS))
    endif
    
    end subroutine AUSMDV_CBT
    !
    
    
    !!HLL类格式,输入QfL和QfR,输出flux(由于耗散比较大不是很成功)
    !subroutine HLLE_CBT(fxsl,QfL,QfR,VgrdF,flux)
    !use MODULE_CFD
    !use Module_CBT
    !use Module_Cmp
    !implicit none
    !real*8, intent (in) ::  fxsl(2:4),QfL(5+ZFGS),QfR(5+ZFGS),VgrdF(2:4)  !定义变量
    !real*8 flux(5+ZFGS),Qf2(5+ZFGS,2),Qf(5+ZFGS)
    !real*8 fctr,cc,V2,Vn,ss
    !real*8 SL,SR,Sf,Sz,HfL,HfR,Hf,Ef,EL,ER
    !real*8 blamda1,blamda2,blamda3
    !real*8 Tmp_T,Tmp_h,Tmp_Cp,RhoR(2),Rhoh(2),RhoCp(2),Gammaf(2),cBar(2),Gamma
    !integer kj,i,k
    !
    !Qf2(:,1) = Qfl(:)
    !Qf2(:,2) = QfR(:)
    !do i = 1,2
    !    RhoR(i) = Vecdot(Qf2(6:5+ZFGS,i),QTCS(1:ZFGS),ZFGS)
    !    Tmp_T = Qf2(5,i)/RhoR(i)
    !    Rhoh(i)  = 0.d0
    !    RhoCp(i) = 0.d0
    !    do kj = 1,ZFGS
    !        call Enthalpy_calc(kj,Tmp_T,Tmp_h)
    !        call Cp_calc(kj,Tmp_T,Tmp_Cp)
    !        Rhoh(i)  = Rhoh(i) + Qf2(5+kj,i)*Tmp_h
    !        RhoCp(i) = RhoCp(i) + Qf2(5+kj,i)*Tmp_Cp
    !    enddo
    !    Gammaf(i) = RhoCp(i)/(RhoCp(i)-RhoR(i))
    !    cBar(i) = dsqrt(Gammaf(i)*Qf2(5,i)/(Qf2(1,i)))
    !end do
    !
    !    !先计算面上特征值
    !HfL = Rhoh(1)/QfL(1) + (.yspfh. QfL(2:4))/2 
    !HfR = Rhoh(2)/QfR(1) + (.yspfh. QfR(2:4))/2 
    !
    !
    !fctr = dsqrt(QfR(1)/QfL(1))        !采用Roe平均计算面上的值
    !Qf(1) = dsqrt(QfL(1)*QfR(1))
    !Qf(6:ZFGS)=dsqrt(QfL(6:ZFGS)*QfR(6:ZFGS))
    !do kj = 2,5
    !    Qf(kj) = (QfL(kj)+QfR(kj)*fctr)/(1+fctr)
    !enddo
    !Hf = (HfL+HfR*fctr)/(1+fctr)
    !Gamma=dsqrt(Gammaf(1)*Gammaf(2))
    !
    !V2 = (.yspfh. Qf(2:4))/2    !中间变量
    !Vn = (Qf(2:4)-VgrdF(:)) .sldj. fxsl(:)
    !cc = dsqrt((Gamma-1.d0)*(Hf-V2))
    !blamda1 = Vn
    !blamda2 = Vn+cc
    !blamda3 = Vn-cc
    !
    !!左右最大波速
    !Vn = (QfL(2:4)-VgrdF(:)) .sldj. fxsl(:) !左
    !cc = dsqrt(Gammaf(1)*QfL(5)/QfL(1))
    !SL = dmin1(blamda3,Vn-cc)
    !
    !Vn = (QfR(2:4)-VgrdF(:)) .sldj. fxsl(:) !右
    !cc = dsqrt(Gammaf(2)*QfR(5)/QfR(1))
    !SR = dmax1(blamda2,Vn+cc)
    !
    !Sf = dmin1(SL,dble(0))
    !Sz = dmax1(SR,dble(0))
    !
    !!计算HLLE通量
    !flux(:) = 0 
    !do k = 1,2
    !    if(k == 1) ss = Sz; if(k == 2) ss = -Sf
    !    if(k == 1) Qf(:) = QfL(:); if(k == 2) Qf(:) = QfR(:)
    !
    !    Ef = Qf(5)/(GAMMA-1)+Qf(1)*(.yspfh. Qf(2:4))/2   !能量
    !    Vn = (Qf(2:4)-VgrdF(:)) .sldj. fxsl(:)
    !
    !    flux(1) = flux(1)+ss*Qf(1)*Vn   !通量
    !    do kj = 2,4
    !        flux(kj) = flux(kj)+ss*Qf(1)*Vn*Qf(kj)+ss*Qf(5)*fxsl(kj)
    !    enddo
    !    flux(5) = flux(5)+ss*(Ef+Qf(5))*Vn+ss*Qf(5)*(VgrdF(:) .sldj. fxsl(:))
    !    flux(6:5+ZFGS) =  flux(6:5+ZFGS)+ss*Qf(6:5+ZFGS)*Vn
    !enddo
    !
    !!转换为守恒变量
    !EL = QfL(5)/(GAMMAf(1)-1)+QfL(1)*(.yspfh. QfL(2:4))/2
    !ER = QfR(5)/(GAMMAf(2)-1)+QfR(1)*(.yspfh. QfR(2:4))/2
    !flux(1) = (flux(1)-Sz*Sf*(QfL(1)-QfR(1)))/(Sz-Sf)
    !do kj = 2,4
    !    flux(kj) = (flux(kj)-Sz*Sf*(QfL(1)*QfL(kj)-QfR(1)*QfR(kj)))/(Sz-Sf)
    !enddo
    !flux(5) = (flux(5)-Sz*Sf*(EL-ER))/(Sz-Sf)
    !flux(6:5+ZFGS)=(flux(6:5+ZFGS)-Sz*Sf*(QfL(6:5+ZFGS)-QfR(6:5+ZFGS)))/(Sz-Sf)
    !end subroutine HLLE_CBT