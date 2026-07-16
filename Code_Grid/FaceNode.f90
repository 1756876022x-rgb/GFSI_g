

!这个程序用于寻找面上的节点,返回值为MJDZS和MJD
subroutine FaceNode(m,j)
    use MODULE_GRID

    implicit none
    integer, intent (in) :: m,j !定义变量
    integer jd


    MJDZS = 3; MJD(:) = 0
    jd = WGSYJDXH(m-1)+j-WGSYMXH(m-1)
    if(WGSYJDXH(m)-WGSYJDXH(m-1) == 4) then        !四面体
	    MJD(1) = WGSYJD(jd)
	    if(mod(j-WGSYMXH(m-1),2) == 1) then 
	        MJD(2) = jd+1; if(MJD(2) > WGSYJDXH(m)) MJD(2) = WGSYJDXH(m-1)+MJD(2)-WGSYJDXH(m)   !第二个节点
	        MJD(2) = WGSYJD(MJD(2))
	        MJD(3) = jd+2; if(MJD(3) > WGSYJDXH(m)) MJD(3) = WGSYJDXH(m-1)+MJD(3)-WGSYJDXH(m)   !第三个节点
	        MJD(3) = WGSYJD(MJD(3))

	    else
	        MJD(2) = jd+2; if(MJD(2) > WGSYJDXH(m)) MJD(2) = WGSYJDXH(m-1)+MJD( 2 )-WGSYJDXH(m) !第二个节点
	        MJD(2) = WGSYJD(MJD(2))
	        MJD(3) = jd+1; if(MJD(3) > WGSYJDXH(m)) MJD(3) = WGSYJDXH(m-1)+MJD(3)-WGSYJDXH(m)   !第三个节点
	        MJD(3) = WGSYJD(MJD(3))
	    endif

    elseif(WGSYJDXH(m)-WGSYJDXH(m-1) == 5) then        !金字塔
	    if(j-WGSYMXH(m-1) == 1) then 
	        MJD(1) = WGSYJD(jd)     !底面有四个节点
 	        MJD(2) = WGSYJD(jd+1)
 	        MJD(3) = WGSYJD(jd+2)
 	        MJD(4) = WGSYJD(jd+3)
            MJDZS = 4
	    else                    !侧面
	        MJD(1) = WGSYJD(jd); if(jd == WGSYJDXH(m-1)+5) MJD(1) = WGSYJD(WGSYJDXH(m-1)+1)
	        MJD(2) = WGSYJD(jd-1)
 	        MJD(3) = WGSYJD(WGSYJDXH(m))
	    endif

    elseif(WGSYJDXH(m)-WGSYJDXH(m-1) == 6) then        !三棱柱
	    if(j-WGSYMXH(m-1) == 1) then      !底面
	        MJD(1) = WGSYJD(jd)
 	        MJD(2) = WGSYJD(jd+1)
 	        MJD(3) = WGSYJD(jd+2)
	    elseif(j-WGSYMXH(m-1) < 5) then    !侧面
	        MJD(1) = WGSYJD(jd)
	        if(j-WGSYMXH(m-1) < 4) then
		        MJD(2) = WGSYJD(jd-1)
 		        MJD(3) = WGSYJD(jd+2)
 		        MJD(4) = WGSYJD(jd+3)   !第四个节点
	        else
		        MJD(2) = WGSYJD(jd-3)
 		        MJD(3) = WGSYJD(jd-1)
 		        MJD(4) = WGSYJD(jd+2)   !第四个节点
	        endif
            MJDZS = 4
	    else                            !顶面
 	        MJD(1) = WGSYJD(jd+1)
	        MJD(2) = WGSYJD(jd)
 	        MJD(3) = WGSYJD(jd-1)
	    endif

    elseif(WGSYJDXH(m)-WGSYJDXH(m-1) == 8) then !六面体
	    if(j-WGSYMXH(m-1) == 1) then       !底面
	        MJD(1) = WGSYJD(jd)
 	        MJD(2) = WGSYJD(jd+1)
 	        MJD(3) = WGSYJD(jd+2)
 	        MJD(4) = WGSYJD(jd+3)
	    elseif(j-WGSYMXH(m-1) < 6) then     !侧面
 	        MJD(1) = WGSYJD(jd)
	        if(j-WGSYMXH(m-1) < 5) then
		        MJD(2) = WGSYJD(jd-1)
  		        MJD(3) = WGSYJD(jd+3)
		        MJD(4) = WGSYJD(jd+4)  !第四个节点
	        else
		        MJD(2) = WGSYJD(jd-4)
  		        MJD(3) = WGSYJD(jd-1)
		        MJD(4) = WGSYJD(jd+3)  !第四个节点
	        endif
	    else                     !顶面
 	        MJD(1) = WGSYJD(jd+2)
 	        MJD(2) = WGSYJD(jd+1)
	        MJD(3) = WGSYJD(jd)
 	        MJD(4) = WGSYJD(jd-1)  !第四个节点
	    endif
        MJDZS = 4
    endif
end subroutine FaceNode