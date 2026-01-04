function [marked] = P1error_indicator2(element,kw0,zz,band_derivative)
n=length(element);
hnow=geth(element,kw0);
hnow2=geth(element,kw0);
marked=[];
for i=1:n
    h=hnow(i);
    elementi=element(i,:);
    zz_element=zz(:,elementi);
    ee=min(abs(zz_element(1:5,:)-zz_element(2:6,:)),[],2);
    %     ee=min(min(abs(zz_element(1:5,:)-zz_element(2:6,:))));
    if sum(ee<0.0001)>0
        marked=[marked,i];
        continue
    end
    vMAX=band_derivative(element(i,:),:);
    vMAX2=[];
    for j=1:5
        vMAX2(j)=sum(max(abs(vMAX(:,j:j+1))));
    end
    tt1=min(ee);

    %     tt=ee'<2*h*vMAX2;
    %     tt2=sum(tt);
    vMAX2=max(max(vMAX));
    %     if tt2>0 && h>0.05%ee<5*h*vMAX2
    if tt1<2*sqrt(2)*h*vMAX2 && h>0.05
        marked=[marked,i];
    end
end


