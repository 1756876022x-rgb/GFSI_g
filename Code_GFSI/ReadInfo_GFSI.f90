

!读取计算信息
subroutine ReadInfo_GFSI()
    use MODULE_GFSI
    implicit none
    real*8 Pai    !定义变量
    real*8, allocatable :: TSDZB2(:,:,:),TSL2(:,:,:),TSLJ2(:,:,:),TSJL2(:,:,:)
    integer i,i2,ierr,k6,j
    character(LEN = 1000) filename,varname1,varname2

    KJWS = 3

    
    
    
    !全局控制文件
    open(1,file = './Input/InputMain.dat')    !打开文件
    read(1,*) !基本参数
    read(1,*) JCZS ;     JCZS = max(JCZS,1)
    read(1,*) SFXS
    read(1,*) JSFS
    read(1,*) SCWGFF
    read(1,*) !迭代步数
    read(1,*) DCDDCS ;   DCDDCS = max(DCDDCS,2)
    read(1,*) DDZS_NS
    read(1,*) FDCDDZS
    read(1,*) XSJDDZS_NS
    read(1,*) !其它参数
    read(1,*) LLMD
    read(1,*) LLYS
    read(1,*) DTREAL_UNSTD
    read(1,*) BCSSJB
    close(1)
    LLDY = LLMD*LLYS*LLYS


    !网格必须动
    if(SCWGFF == 0 .and. (JSFS == 2 .or. JSFS == 3 .or. JSFS == 4)) then 
        !必须重设SCWGFF
        write(*,*) ' !!! SCWGFF in InputGrid.dat should not be 0 when mesh need to be dynamic.'
        stop -1        
    !网格不动
    elseif(SCWGFF /= 0 .and. (JSFS == 0 .or. JSFS == 1)) then            
        !纠正错误然后继续
        SCWGFF = 0 
        write(*,*) ' !!! SCWGFF is forced to be 0 when rigid mesh is used.'   
    endif
    
    
    
    
    !续算
    SSJBS0 = 0; TOTAL_TIME = 0
    if(SFXS /= 0) then    !如果是续算
        open(1,file = './Input/XuSuan/XS.dat')
        read(1,*) SSJBS0
        if(JSFS == 2) read(1,*) DTREAL,TOTAL_TIME                   !在气弹分析时, dt的计算在CFD之后因此需要输入给CFD
        close(1)
    endif    !如果是续算
    

    
    
    !定常
    if(JSFS == 0) then 

        SSJBS0 = -1
        FDCDDZS = 0
        
        
        
    !网格不动非定常
    elseif(JSFS == 1) then 

        !没什么需要特殊处理的
        
        
        
    !读取气弹分析的基本计算信息
    elseif(JSFS == 2 .or. JSFS == 3) then

        open(1,file = './Input/FSI/InputFSI.dat')
        read(1,*)
	    read(1,*) SFZXCZ    !是否振型插值
	    read(1,*) BJZS_FSI
	    if(BJZS_FSI < 1) then
	        write(*,*) 'No boundary is selected for FSI analysis.'; pause
	    endif

	    allocate (BJFB_FSI(0:BJZS_FSI)); BJFB_FSI(:) = 0    !分配空间并赋值
	    read(1,*) (BJFB_FSI(i), i = 1,BJZS_FSI)
        read(1,*) SJJD_FSI; SJJD_FSI = min(4, max(1,SJJD_FSI)); if(SJJD_FSI == 3) SJJD_FSI = 2    !时间推进的精度
        read(1,*) DDCSMZQ
        read(1,*) JQXS
	    close(1)
        
        if(JQXS < 0 .or. JQXS > 1) then
            write(*,*) 'JQXS Err. '
            stop -1
        endif

        allocate (MODENAME(BJZS_FSI),VALUENAME(BJZS_FSI))    !分配空间
        do i = 1,BJZS_FSI
            write(MODENAME(i),"(I2)") i
            VALUENAME(i) = './Input/XuSuan/PARA_FSI_'//(trim(adjustl(MODENAME(i))))    !续算文件
            MODENAME(i) = './Input/FSI/boundmode'//(trim(adjustl(MODENAME(i))))
        enddo

        allocate(FSI_BJ(BJZS_FSI))

        if(SFZXCZ == 1) call Mode_CSD2CFD()
        
        if(SFXS == 0) then
            
            open(1,file= MODENAME(1))
            read(1,*) ZXZS
            close(1)
            
            do i=1,BJZS_FSI
                varname1 = 'variables=t'
                do j=1,ZXZS
                    write(varname2,*) j
                    varname1 = trim(adjustl(varname1)) // ',ksi' // trim(adjustl(varname2))
                enddo
                write(filename,*) i
                write(filename,*) './Output/GeneralDisplacement_',trim(adjustl(filename)),'.plt'
                open(1,file = filename)
                write(1,*) trim(varname1)
                close(1)    !清空文件

                varname1 = 'variables=t'
                do j=1,ZXZS
                    write(varname2,*) j
                    varname1 = trim(adjustl(varname1)) // ',Q' // trim(adjustl(varname2))
                enddo
                write(filename,*) i
                write(filename,*) './Output/GeneralForce_',trim(adjustl(filename)),'.plt'
                open(1,file = filename)
                write(1,*) trim(varname1)
                close(1)    !清空文件

                varname1 = 'variables=t'
                do j=1,ZXZS
                    write(varname2,*) j
                    varname1 = trim(adjustl(varname1)) // ',eta' // trim(adjustl(varname2))
                enddo
                write(filename,*) i
                write(filename,*) './Output/GeneralVelocity_',trim(adjustl(filename)),'.plt'
                open(1,file = filename)
                write(1,*) trim(varname1)
                close(1)    !清空文件
            enddo
        endif
       

    !读取6DOF计算的基本信息
    elseif(JSFS == 4) then

        open(1,file = './Input/SDOF/Input6DOF.dat')    !打开文件
        read(1,*)
	    read(1,*) BJZS_SDOF    !六自由度分离计算的边界数目
	    if(BJZS_SDOF < 1) then
	        write(*,*) 'No boundary is selected for 6DOF analysis.'
	        pause
	    endif

	    allocate (BJFB_SDOF(0:BJZS_SDOF),WGFB_SDOF(0:BJZS_SDOF)); BJFB_SDOF(:) = 0; WGFB_SDOF(:) = 0    !分配空间并赋值
	    read(1,*) (BJFB_SDOF(i), i = 1,BJZS_SDOF)
	    read(1,*) (WGFB_SDOF(i), i = 1,BJZS_SDOF)

        allocate (GTZL6(BJZS_SDOF),ZDGL6(2:4,BJZS_SDOF),ZXZB6(2:4,BJZS_SDOF),ZLFX6(2:4,BJZS_SDOF),TSDZS6(BJZS_SDOF))    !分配空间并赋值
        i2 = BJZS_SDOF*6
        allocate (TSDZB2(2:4,i2,BJZS_SDOF),TSL2(2:4,i2,BJZS_SDOF),TSLJ2(2:4,i2,BJZS_SDOF),TSJL2(2:4,i2,BJZS_SDOF))
	    allocate (GYWY6(12,BJZS_SDOF),GYHS6(12,4,BJZS_SDOF),GYQDL6(6,4,BJZS_SDOF),GYQDL6_CZ(6),GYWL6(6))
	    GYWY6(:,:) = 0.; GYHS6(:,:,:) = 0.; GYQDL6(:,:,:) = 0.

        !Liao
        allocate(SDOF_BJ(BJZS_SDOF))
        allocate (SDOFNAME(BJZS_SDOF))    !分配空间

	    do i = 1,BJZS_SDOF    !循环边界，进行数据读取

            write(SDOFNAME(i),"(I2)") i
            SDOFNAME(i) = './Input/XuSuan/PARA_SDOF_'//(trim(adjustl(SDOFNAME(i))))    !续算文件

            !Liao
            allocate(SDOF_BJ(i)%GYWY_SAVE(12),SDOF_BJ(i)%GYHS_SAVE(12,4),SDOF_BJ(i)%GYQDL_SAVE(6,4))

            SDOF_BJ(i)%GYWY_SAVE(:) = 0
            SDOF_BJ(i)%GYHS_SAVE(:,:) = 0
            SDOF_BJ(i)%GYQDL_SAVE(:,:) = 0

            read(1,*)
            read(1,*) GTZL6(i)
            read(1,*) ZDGL6(:,i)
            read(1,*) ZXZB6(:,i)
            read(1,*) ZLFX6(:,i)    !重力方向
	        Pai = .slqm. ZLFX6(:,i); ZLFX6(:,i) = ZLFX6(:,i)/Pai
            read(1,*) SDOF_BJ(i)%GYWY_SAVE(7:9)
            read(1,*) SDOF_BJ(i)%GYWY_SAVE(10:12)
            read(1,*) TSDZS6(i)
            do i2 = 1,TSDZS6(i)   !循环弹射点
                read(1,*)
                read(1,*) TSDZB2(:,i2,i)
                read(1,*) TSL2(:,i2,i)
                read(1,*) TSLJ2(:,i2,i)    !弹射力矩
                read(1,*) TSJL2(:,i2,i)
            enddo
        enddo

        read(1,*)
        read(1,*) SJJD_SDOF; SJJD_SDOF = min(4, max(1,SJJD_SDOF)); if(SJJD_SDOF == 3) SJJD_SDOF = 2    !时间推进的精度
        read(1,*) DTREAL_SDOF
	    close(1)

	    i2 = 0
	    do i = 1,BJZS_SDOF
	        i2 = max(i2,TSDZS6(i))    !计算最大值
        enddo
        allocate (TSDZB6(2:4,i2,BJZS_SDOF),TSL6(2:4,i2,BJZS_SDOF),TSLJ6(2:4,i2,BJZS_SDOF),TSJL6(2:4,i2,BJZS_SDOF))
        TSDZB6(:,:,:) = 0.; TSL6(:,:,:) = 0.; TSLJ6(:,:,:) = 0.; TSJL6(:,:,:) = 0.
	    do i = 1,BJZS_SDOF    !变量赋值
            do i2 = 1,TSDZS6(i)
                TSDZB6(:,i2,i) = TSDZB2(:,i2,i)
                TSL6(:,i2,i) = TSL2(:,i2,i)
                TSLJ6(:,i2,i) = TSLJ2(:,i2,i)    !弹射力矩
                TSJL6(:,i2,i) = TSJL2(:,i2,i)
	        enddo
	    enddo
        deallocate (TSDZB2,TSL2,TSLJ2,TSJL2)    !释放空间

        if(SFXS == 0) then    !如果初次计算
            do i=1,BJZS_SDOF
                write(filename,*) i
                write(filename,*) './Output/GeneralDisplacement_',trim(adjustl(filename)),'.plt'
                open(1,file = filename)
                write(1,*)  'variables=t,x,y,z,phi,theta,psi'
                close(1)

                write(filename,*) i
                write(filename,*) './Output/GeneralVelocity_',trim(adjustl(filename)),'.plt'
                open(1,file = filename)
                write(1,*)  'variables=t,u,v,w,Wx,Wy,Wz'
                close(1)
                
                write(filename,*) i
                write(filename,*) './Output/GeneralForce_',trim(adjustl(filename)),'.plt'
                open(1,file = filename)
                write(1,*)  'variables=t,Fx,Fy,Fz,Mx,My,Mz'    !写文件头
                close(1)
            enddo

        else    !否则读取初值
            do i = 1,BJZS_SDOF    !循环边界，进行数据读取
                open(1,file = SDOFNAME(i),form='unformatted')
                read(1) SDOF_BJ(i)%GYWY_SAVE(:)
                read(1) SDOF_BJ(i)%GYHS_SAVE(:,:)
                read(1) SDOF_BJ(i)%GYQDL_SAVE(:,:)
                close(1)    !读取结束
            enddo
        endif

    endif
end subroutine ReadInfo_GFSI
