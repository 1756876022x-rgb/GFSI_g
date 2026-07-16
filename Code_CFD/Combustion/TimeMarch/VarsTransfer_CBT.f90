
    ! Caution！！！ 此处要求W存储上一步的值！！否则Newton迭代很可能不收敛
    ! 守恒变量转化为原始变量
    SUBROUTINE U2W_CBT(U,ZFMD,W,m)
    use MODULE_CFD
    use Module_CBT
    use Module_Cmp
    implicit none
    real*8 U(5),W(5),ZFMD(ZFGS)             !W(Rho,u,v,w,p),
    real*8 F,DifF,Tmp_T1,Tmp_T2,Tmp_H,Tmp_Cp,RhoR,RhoH,RhoCp,dT,Const
    integer i,k
    integer m

    W(1) = U(1)
    W(2) = U(2)/W(1)
    W(3) = U(3)/W(1)
    W(4) = U(4)/W(1)

    ! 
    ZFMD(ZFGS) = W(1)-sum(ZFMD(1:ZFGS-1))
    RhoR   = Vecdot(ZFMD,QTCS,ZFGS)
    Tmp_T1 = W(5) / RhoR    !上一步温度值
    Const  = U(5) - 0.5*W(1)*(.yspfh. W(2:4))


    !迭代求T****************************************
    do i = 1,100000
        RhoH  = 0.d0
        RhoCp = 0.d0

        do k = 1,ZFGS
            call Enthalpy_calc(k,Tmp_T1,Tmp_H)
            call Cp_calc(k,Tmp_T1,Tmp_Cp)
            RhoH  = RhoH  + ZFMD(k)*Tmp_H
            RhoCp = RhoCp + ZFMD(k)*Tmp_Cp
        end do

        F      = RhoH - RhoR*Tmp_T1 - Const
        DifF   = RhoCp - RhoR
        dT     = - F/DifF
        Tmp_T2 = Tmp_T1 + dT
        Tmp_T1 = Tmp_T2

        if(Tmp_T1<ZDWD.OR.Tmp_T1>ZGWD) then
            write(*,*) ' !!! calculation for T Failed @ U2W !!!!'
            pause
        endif

        !zcx修改两种情况：1、如果距1000K较远，直接采用通用标准；2、如果距1000K较近（10e-6以内），采用较低的收敛标准
        if(dabs(Tmp_T1-4.0)<1e-6)then
            if(dabs(dT/Tmp_T1)<1e-6.or.dabs(dT)<1e-16) then
                ! call zcx_for_debug(i,m)
                exit
            endif
        else
            if(dabs(dT/Tmp_T1)<Newton_iteration_standard.or.dabs(dT)<1e-16) then
                ! call zcx_for_debug(i,m)
                exit
            endif
        endif

    end do

    if(i==100001) then 
        write(*,*) 'Newton Iteration Failed!!!'
        !zcx for debug----------------------------------------------
        write(*,*) dT,Tmp_T2,Tmp_T1
        write(*,*)"************************************"
        pause
    endif

    ! #**# Debug #**# ! 
    !!直接求T*************************************
    !
    !RhoCp = 0.d0
    !do k = 1,ZFGS
    !    call Cp_calc(k,Tmp_T1,Tmp_Cp)
    !    RhoCp = RhoCp + ZFMD(k)*Tmp_Cp
    !end do
    !Tmp_T2=Const/(RhoCp - RhoR)
    ! #**# Debug #**# ! 

    W(5) = RhoR*Tmp_T2

    end subroutine

    !原始变量转换到守恒变量
    subroutine W2U_CBT(W,ZFMD,U)
    use MODULE_CFD
    USE Module_CBT
    use Module_Cmp
    implicit none
    real*8 U(5),W(5),ZFMD(ZFGS)
    real*8 Tmp_T,RhoR,RhoH,Tmp_H
    integer i,k

    U(1) = W(1)
    U(2) = W(1)*W(2)
    U(3) = W(1)*W(3)
    U(4) = W(1)*W(4)

    RhoR =  Vecdot(ZFMD,QTCS,ZFGS)
    Tmp_T = W(5)/RhoR

    RhoH = 0.d0
    do k = 1,ZFGS
        call Enthalpy_calc(k,Tmp_T,Tmp_H)
        RhoH = RhoH + ZFMD(k)*Tmp_H
    end do

    U(5) = RhoH - RhoR*Tmp_T + 0.5d0*W(1)*(.yspfh. W(2:4))

    end subroutine





