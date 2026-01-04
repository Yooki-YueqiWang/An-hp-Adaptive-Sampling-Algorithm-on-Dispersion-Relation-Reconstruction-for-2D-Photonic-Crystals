function [aa] = elemstiff2d2(nodes,coord,epsilon,mode)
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
auv11 =  0;
auv12 = -(at * (b1 ) /  6)*1i...
    + (at * (b2 ) /  6)*1i ;
auv13 = - (at * (b1 ) / 6)*1i...
    + (at * (b3 ) / 6)*1i ;
auv21 =- (at * (b2 ) / 6)*1i...
    + (at * (b1 ) / 6)*1i ;
auv22 = 0;
auv23 =  -(at * (b2 ) / 6)*1i...
    + (at * (b3 ) / 6)*1i ;
auv31 = - (at * (b3 ) / 6)*1i...
    +(at * (b1 ) / 6)*1i ;
auv32 =  -(at * (b3 ) / 6)*1i...
    + (at * (b2 ) / 6)*1i ;
auv33 = 0;
aa = aa + [auv11 auv21 auv31;auv12 auv22 auv32;auv13 auv23 auv33];
return 
end