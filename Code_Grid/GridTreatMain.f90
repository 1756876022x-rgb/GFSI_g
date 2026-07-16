
    ! ** **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  ** *
    !All Rights Reserved by Jiang Yuewen and Pro. Ye Zhengyin

    !This work is subject to copyright. All rights are reserved, whether the whole or part of the material
    !is concerned, specifically the rights of translation, reprinting, reuse of illustrations, recitation,
    !broadcasting, reproduction on microfilm or in any other way, and storage in data banks. Duplication
    !of this publication or parts thereof is permitted only under the provisions of Jiang Yuewen and Pro. Ye Zhengyin

    !This program is developed by Jiang Yuewen, Ye`s Team of Northwestern Polytechnical University
    !All codes are programmed by Jiang Yuewen, except the ones stated.


    !GridTreat means "Grid Treatment". 

    !Any problem, please contact to Jiang: yuewenj@gmail.com

    !Enjoy it!
    !Since 2010


    !If you find some bugs, please make a mark and relate to me.
    !If you add some codes, you can state the rights below.



    ! **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  **  ** *

    !网格处理的主程序
    subroutine GridTreat
    use MODULE_GRID
    implicit none
    integer ierr,iflag    !定义变量

    !计算邻居
    call CalNeighbour()

    !获取边界信息
    call BoundaryGridTreat()

    !进行网格处理
    if((SCWGFF == 1) .and. (SSJBS > 1)) then
        call DynamicGrid()                     !DynamicGrid
        call BoundaryGridTreat()
    elseif((SCWGFF == 2) .and. (SSJBS > 1)) then
        call RBFMethod(iflag)                  !RBF
        call BoundaryGridTreat()
    elseif((SCWGFF == 30) .and. (SCWGFF < 40)) then
        call ChimeraGridMain()                 !嵌套
        call BoundaryGridTreat()
    else
        write(*,*) '  GridTreat did nothing.'
    endif

    !输出网格到CFD
    call Grid2CFD()

    !释放内存
    call Finalize_Grid()
    end subroutine GridTreat