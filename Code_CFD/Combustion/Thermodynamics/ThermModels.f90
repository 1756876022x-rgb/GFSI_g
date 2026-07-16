
    ! 计算热力学常数 使用多项式拟合数据 注意多项式中的变量T是有量纲的
    ! i: 组分 T：温度(温度) Cp:定压比热(无量纲)
    Subroutine Cp_calc(i,T,Cp) !i 表示第i种组分
    use MODULE_CFD
    use Module_CBT
    use Module_Cmp
    implicit none
    real*8 tmp_T(5),poly_coe(5),T,Cp,tmp
    real*8 T_aster
    integer i,k

    T_aster = T * CKWD

    if(T_aster < RLXWDFW(1,i)) then
        Poly_coe(1:5) = RLXXS(1:5,4,i)
    elseif(T_aster < RLXWDFW(3,i)) then
        Poly_coe(1:5) = RLXXS(1:5,2,i) 
    elseif(T_aster < RLXWDFW(2,i)) then
        Poly_coe(1:5) = RLXXS(1:5,1,i)
    else
        Poly_coe(1:5) = RLXXS(1:5,3,i)
    endif

    tmp_T(1) = 1.d0
    do k = 2,5
        tmp_T(k) = T_aster * tmp_T(k-1)
    end do

    tmp = Vecdot(tmp_T,Poly_Coe,5)
    !tmp = Poly_Coe(1)
    Cp = tmp * QTCS(i)

    end Subroutine


    ! i: 组分 T：温度(无量纲) H:焓(无量纲) T_aster: 有量纲温度
    subroutine Enthalpy_calc(i,T,H) !i 表示第i种组分

    use MODULE_CFD
    use Module_CBT
    use Module_Cmp
    implicit none
    real*8 tmp_T(7),poly_coe(6),T,tmp,T_aster,H
    integer i,k

    T_aster = T * CKWD

    if(T_aster < RLXWDFW(1,i)) then
        Poly_coe(1:6) = RLXXS(1:6,4,i)
    elseif(T_aster < RLXWDFW(3,i)) then
        Poly_coe(1:6) = RLXXS(1:6,2,i) 
    elseif(T_aster < RLXWDFW(2,i)) then
        Poly_coe(1:6) = RLXXS(1:6,1,i)
    else
        Poly_coe(1:6) = RLXXS(1:6,3,i)
    endif

    tmp_T(1) = 1.d0
    tmp = 1.d0
    do k = 2,5
        tmp = tmp + 1.d0
        tmp_T(k) = T_aster * tmp_T(k-1) * (tmp-1.d0) / tmp
    end do
    tmp_T(6) =  1.d0 / T_aster

    tmp = Vecdot(tmp_T,Poly_Coe,6)
    H = tmp * QTCS(i) * T 

    end subroutine
    
    

    ! 计算Gamma
    subroutine Gamma_Calc(W,ZFMD,Gamma)
    use MODULE_CFD
    use Module_CBT
    use Module_Cmp
    implicit none
    real*8 RhoR,Tmp_T,RhoCp,Gamma,Tmp_Cp
    real*8 W(5),ZFMD(ZFGS)
    integer kj

    RhoR = Vecdot(ZFMD,QTCS,ZFGS)
    Tmp_T = W(5)/RhoR
    RhoCp = 0.d0
    do kj = 1,ZFGS
        call Cp_calc(kj,Tmp_T,Tmp_Cp)
        RhoCp = RhoCp + ZFMD(kj)*Tmp_Cp
    enddo
    Gamma = RhoCp/(RhoCp-RhoR)

    end subroutine



