

!CSD的主程序
subroutine Main_CSD()
    use MODULE_GFSI
    implicit none
    integer i,m    !定义变量


    write (*,*)
    write (*,*) '  ***call the CAE Solver.....'
    
    call ReadGridInfo3()          !读取网格

    !进行边界运动
    if(JSFS == 0 .or. JSFS == 1) then
        write(*,*) '  CSD did nothing.'
    elseif(JSFS == 2 .or. JSFS == 3) then
        write(*,*) '  FSI is working.'
        call FSI_Mode()               !基于模态的气弹
    elseif(JSFS == 4) then
        write(*,*) '  SDOF is working.'
        call SixDOFMain()             !求解6DOF方程
    else
        write(*,*) '  Err in JSFS.'
        stop -1
    endif
    
    !CSD后处理，保存网格
    call PostTreat_CSD()

    write (*,*) '  ***CAE Solver is finished.'
    write (*,*)

end subroutine Main_CSD
