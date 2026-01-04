function [v] = band_function_derivative(u,k,A2,A3,A4,BB,BOUN,zz)
%v=band_function_derivative(d(:,1),k,A2,A3,A4,BB,BOUN)
AA1=A2+2*k(1)*A4;
AA2=A3+2*k(2)*A4;
for i=length(BOUN):-1:1
    AA1(BOUN(2,i),:)=AA1(BOUN(1,i),:) + AA1(BOUN(2,i),:);  AA1(:,BOUN(2,i))=AA1(:,BOUN(1,i)) + AA1(:,BOUN(2,i));
    AA1(BOUN(1,i),:)=[];
    AA1(:,BOUN(1,i))=[];

    AA2(BOUN(2,i),:)=AA2(BOUN(1,i),:) + AA2(BOUN(2,i),:);  AA2(:,BOUN(2,i))=AA2(:,BOUN(1,i)) + AA2(:,BOUN(2,i));
    AA2(BOUN(1,i),:)=[];
    AA2(:,BOUN(1,i))=[];
end
v(1)=(u'*AA1*u)/(u'*BB*u)/zz/2/4/pi/pi;
v(2)=(u'*AA2*u)/(u'*BB*u)/zz/2/4/pi/pi;
v=real(v);
