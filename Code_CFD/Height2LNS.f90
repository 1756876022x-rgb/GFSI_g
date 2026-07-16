    function Height2LNS(height,Ma)
    implicit none
    integer found
    real*8 height,Height2LNS,Ma
    real*8 alt1,temp1,press1,dens1,a1,visc1
    real*8 alt2,temp2,press2,dens2,a2,visc2
    real*8 temp,press,dens,a,visc,da,db

    alt1 = 1e9
    temp1 = 0
    press1 = 0
    dens1 = 0
    a1 = 0
    visc1 = 0

    found = 0

    open(1,file='.\Input\Atmos.dat')
    read(1,*) !Headers
    read(1,*) !Units
    do while(.not. EOF(1))
        alt2 = alt1 ; temp2 = temp1 ; press2 = press1 ; dens2 = dens1 ; a2 = a1 ; visc2 = visc1
        read(1,*) alt1,temp1,press1,dens1,a1,visc1

        if(height >= alt2 .and. height < alt1) then
            found = 1
            exit
        endif
    enddo
    close(1)
    
    if(found == 0) then
        write(*,*) 'Err, wrong height = ',height, ' km given. Plz check input file and Atmos.dat'
        stop -1
    endif

    da = (height - alt2) / (alt1 - alt2)
    db = (alt1 - height) / (alt1 - alt2)

    temp  = temp1  * da + temp2  * db
    press = press1 * da + press2 * db
    dens  = dens1  * da + dens2  * db
    a     = a1     * da + a2     * db
    visc  = visc1  * da + visc2  * db
    
    !write(*,*) alt2,alt1,temp,press,dens,a,visc

    Height2LNS = dens * Ma * a / visc
    end