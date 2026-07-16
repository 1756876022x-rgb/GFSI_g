
    



    subroutine zcx_debug_for_two_order(m)
    use MODULE_CFD
    use Module_CBT
    implicit none
    integer::m

    if(dabs(YSBL(5,m))>1.e10)then
        write(*,*)"warning!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
        write(*,*)m
        write(*,*)YSBL(:,m)
        write(*,*)
        pause
    endif


    end subroutine zcx_debug_for_two_order



    subroutine zcx_debug_for_two_order1()
    use MODULE_CFD
    use Module_CBT
    implicit none

    integer::m
    
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        !if(m==3739)then
        !    write(*,*)YSBL(:,m)
        !    pause
        !endif
        
        if(dabs(YSBL(5,m))>1.e10)then
            write(*,*)"Ñ­»·warning!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
            write(*,*)m
            write(*,*)YSBL(:,m)
            write(*,*)
            pause
        endif
    enddo


    end subroutine zcx_debug_for_two_order1