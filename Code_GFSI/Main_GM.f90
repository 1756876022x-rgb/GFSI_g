

!GM的主程序
subroutine Main_GM()
    implicit none

    write (*,*)
    write (*,*) '  ***call GridTreat.....'

    call InfoTreat_GM()
    call GridTreat()

    !输出信息
    write (*,*) '  ***GridTreat is finished.'
    write (*,*)
end subroutine Main_GM
