
    ! ** **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  ** *
    !All Rights Reserved by Jiang Yuewen and Pro. Ye Zhengyin
    !
    !This work is subject to copyright. All rights are reserved, whether the whole or part of the material
    !is concerned, specifically the rights of translation, reprinting, reuse of illustrations, recitation,
    !broadcasting, reproduction on microfilm or in any other way, and storage in data banks. Duplication
    !of this publication or parts thereof is permitted only under the provisions of Jiang Yuewen and Pro. Ye Zhengyin
    !
    !This program is developed by Jiang Yuewen, Ye`s Team of Northwestern Polytechnical University
    !All codes are programmed by Jiang Yuewen, except the ones stated.
    !
    !UAS3D means "Unstructured grid based Aerodynamics Simulation". 
    !
    !The basic parameters for calculation are: rho, u, v, w, P.
    !Non-Dimensionalized by the parameters of free-stream flow: 
    !   rho/rho_inf, u/a_inf, v/a_inf, w/a_inf, P/rho_inf/a_inf/a_inf, 
    !   and k/a_inf/a_inf, omega*mu_laminar_inf/rho_inf/a_inf/a_inf for k-omega model, (corrected by SYD)
    !   and x/c_ref, y/c_ref, z/c_ref.
    !
    !Any problem, please contact Jiang: yuewenj@gmail.com
    !
    !Enjoy it!
    !Since 2010
    !
    !If you find some bugs, please make a mark and relate to me.
    !If you add some codes, you can state the rights below.
    !
    ! **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  ** *

    subroutine UAS3D
    use MODULE_CFD
    USE Module_CBT
    implicit none
    integer iXSJBS_ZS

    call cpu_time(CLOCK_START)

    call ShowBanner

    !初始化变量,读取基本的流场设置及网格信息
    call Init_ReadCalInfo

    !计算所需要的网格参数
    call CalGridParameter

    !初始化流场
    call FlowInitial
    
    ! 初始化化学反应的相关变量
    if(SFHXFY==1) call InitCBT

    
    if(SSJBS > DCDDCS) then
        write(*,*) '  Begin the Unsteady Step....'
        iXSJBS_ZS = XSJDDZS_NS
    else
        write(*,*) '  Begin the Steady Step....'
        iXSJBS_ZS = DDZS_NS
    endif

    if(SSJBS > DCDDCS) CFL_TL = max(CFL_TL,1.)

    !虚时间迭代开始
    do XSJBS = 1,iXSJBS_ZS

        !对网格进行循环
        do WGTSDQ = 1,WGTSZS

            !特殊处理，流场诊断
            call SpecialTreat

            if(SFHXFY == 0) then
                !进行面上值的插值重构
                call Reconstruction

                !求解NS方程:CalLocalDt已置入NSSolver中，则NSSolver必须先于TMSolver进行
                call NSSolver
            else
                ! 化学反应计算
                call Reconstruction_CBT
                call CBTSolver
            endif


            !求解湍流模型方程
            if((NXJSLX >= 20) .and. (NXJSLX < 100)) call TMSolver

        enddo

        !虚时间后处理
        call PostTreat

        !已经收敛则跳出虚时间迭代
        if((XSJBS > 50) .and. (ZDCZ_E < SLBZ_NS)) exit

        if(isnan(PJCZ_E1)) then
            write(*,*)
            write(*,*) '**********'
            write(*,*) '  The Calculation Crashed. Please Check the Mesh, Boundary, or CFL Number, etc.'
            write(*,*)
            pause; stop
        endif

        if(SSJBS == 0 .and. ifexit /= 0) exit

    enddo !虚时间迭代结束

    !更新双时间步非定常数据
    if(SSJBS >= DCDDCS-1) call UnsteadyValueUpdate

    !实时间后处理
    XSJBS = 0; call PostTreat

    close(3000)
    close(4000)

    !释放CFD内存空间
    call ModuleFinal
    end subroutine UAS3D
