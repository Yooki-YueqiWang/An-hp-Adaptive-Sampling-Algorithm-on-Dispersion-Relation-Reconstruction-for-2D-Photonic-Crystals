function [aa] = elemstiff2d1(nodes,coord,epsilon,mode)
aa    = zeros(3,3); %单刚初始化
xe    = coord(nodes,:); %相关节点的坐标
if mode == 0
    at = 1/epsilon;
else
    at = 1;
end
b1 = xe(2,2) - xe(3,2);
b2 = xe(3,2) - xe(1,2);
b3 = xe(1,2) - xe(2,2);
c1 = xe(3,1) - xe(2,1);
c2 = xe(1,1) - xe(3,1);
c3 = xe(2,1) - xe(1,1);
T = det([xe(1,1),xe(1,2),1;xe(2,1),xe(2,2),1;xe(3,1),xe(3,2),1])/2;
auv11 = at * (b1^2 + c1^2 )/(4 * T) ;
auv12 = at * (b1*b2 + c1*c2)/(4 * T) ;
auv13 = at * (b1*b3 + c1*c3)/(4 * T) ;
auv21 = at * (b1*b2 + c1*c2)/(4 * T) ;
auv22 = at * (b2^2 + c2^2 )/(4 * T) ;
auv23 = at * (b3*b2 + c3*c2)/(4 * T) ;
auv31 = at * (b1*b3 + c1*c3)/(4 * T) ;
auv32 = at * (b3*b2 + c3*c2)/(4 * T) ;
auv33 = at * (b3^2 + c3^2 )/(4 * T) ;
aa = aa + [auv11 auv21 auv31;auv12 auv22 auv32;auv13 auv23 auv33];
return 
end