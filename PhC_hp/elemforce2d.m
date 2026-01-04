function [bb] = elemforce2d(nodes,coord,epsilon,mode)
bb    = zeros(3,3); %单刚初始化
xe    = coord(nodes,:); %相关节点的坐标
if mode == 0
    at = 1;
else
    at = epsilon;
end
b1 = xe(2,2) - xe(3,2);
b2 = xe(3,2) - xe(1,2);
c1 = xe(3,1) - xe(2,1);
c2 = xe(1,1) - xe(3,1);

T = det([xe(1,1),xe(1,2),1;xe(2,1),xe(2,2),1;xe(3,1),xe(3,2),1])/2;
% abs(b1*c2-b2*c1)/2;

f1 = at *  T / 12;
f2 = at *  T / 6; 
bb = bb + [f2 f1 f1; f1 f2 f1; f1 f1 f2];
return
end