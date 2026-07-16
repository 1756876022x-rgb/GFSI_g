

!时间积分的主程序
subroutine TimeMarchMain_CBT()
    use MODULE_CFD
    use Module_CBT
    implicit none

    
    !计算湍流模型和NS方程的当地时间步长,并获得Jacob矩阵的最大特征值
    call CalLocalDt_CBT

    if(SFFL==0) then
        
        !Runge-Kutta显式时间推进
        if(SJTJFF == 0) then
            call RungeKutta4_CBT()
        !不存储Jacob矩阵的LU-SGS
        elseif(SJTJFF == 21) then
            call LUSGS_CBT()            
        else
            write(*,*) 'SJTJFF Err.'
            stop -1
        endif
        
    ! 更新流场变量
    call VarsUpdate()

    else
        call Splitter_Solver()
    endif


end subroutine TimeMarchMain_CBT
