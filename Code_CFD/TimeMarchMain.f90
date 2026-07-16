

!时间积分的主程序
subroutine TimeMarchMain()
    use MODULE_CFD
    implicit none

    !Runge-Kutta显式时间推进
    if(SJTJFF == 0) then
        call RungeKutta4()
    
    !不存储Jacob矩阵的LU-SGS
    elseif(SJTJFF == 21) then
        call LUSGS2()            

    !不存储Jacob矩阵的对称高斯赛德尔迭代
    elseif(SJTJFF == 23) then
        GSSMCS = 6
        call SymGS1_JacobFree()
        
    else

        write(*,*) 'SJTJFF Err.'
        stop -1
    endif

end subroutine TimeMarchMain
