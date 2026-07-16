

    ! ** **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  ** *
    !All Rights Reserved by Jiang Yuewen and Pro. Ye Zhengyin

    !This work is subject to copyright. All rights are reserved, whether the whole or part of the material
    !is concerned, specifically the rights of translation, reprinting, reuse of illustrations, recitation,
    !broadcasting, reproduction on microfilm or in any other way, and storage in data banks. Duplication
    !of this publication or parts thereof is permitted only under the provisions of Jiang Yuewen and Pro. Ye Zhengyin

    !This program is developed by Jiang Yuewen, Ye`s Team of Northwestern Polytechnical University
    !All codes are programmed by Jiang Yuewen, except the ones stated.


    !GFSI represents 'Generalized FSI'

    !Any problem, please contact to Jiang: yuewenj@gmail.com

    !Enjoy it!
    !Since 2011.12


    !If you find some bugs, please make a mark and relate to me.
    !If you add some codes, you can state the rights below.



    ! **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  ** *
    !主程序
    program GFSI
    use MODULE_GFSI
    implicit none
    real clock1,clock2    !定义变量
    
    write(*,*)
    write(*,*) '******************************************************************************'
    write(*,*) '      本六自由度分离与气弹程序由西工大叶正寅课题组蒋跃文编写'
    write(*,*) '******************************************************************************'
    write(*,*)
    
    call cpu_time(clock1)

    !读取GFSI计算信息
    call ReadInfo_GFSI()   

    !读取CFD计算信息
    call ReadInfo_CFD()    

    !读取网格处理信息
    call ReadInfo_GM()     

    !准备停算文件
    open(0,file='DeleteToStop.txt')
    write(0,*) 'To interrupt calculation, delete this file then wait.'
    close(0)

    !开始物理时间求解
    do SSJBS = SSJBS0+1,FDCDDZS
        write(*,"(//2X,' ****** The real timestep number =',I6)") SSJBS

        !判断是否计算终止
        open(0,file='DeleteToStop.txt',status='old',iostat=ifexit)
        close(0)

        !计算终止或达到给定步数则保存数据
        if(mod(SSJBS,BCSSJB) == 0 .or. ifexit /= 0 .or. SSJBS == FDCDDZS) then
            savedata = 1
        else
            savedata = 0
        endif

        !调用网格处理程序
        call Main_GM()

        !调用CFD计算流场
        call Main_CFD()

        !调用结构求解程序
        call Main_CSD()

        !保存续算标识
        if(savedata == 1) then
            open(0,file = './Input/XuSuan/XS.dat')
            write(0,*) SSJBS
            if(JSFS == 2) write(0,*) DTREAL,TOTAL_TIME
            close(0)
        endif

        if(ifexit /= 0) exit
    enddo

    call cpu_time(clock2)
    write(*,"('   Wonderful, it is finished, total spend is(Mins):',F7.4)") (clock2-clock1)/60./JCZS
    end program GFSI    !主程序结束
