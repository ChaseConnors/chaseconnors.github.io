
clear
close all
clc

data = readmatrix("ASEN2802_InfiniteWing_FullRange.csv")
q_inf = data(:,5);
alpha = data(:,8);
ports = data(:,15:30);

blockSize = 20;

numCases = size(data,1) / blockSize;

results = zeros(numCases,18);

for i = 1:numCases

    startRow = (i-1)*blockSize + 1;
    endRow = i*blockSize;

    q_mean = mean(q_inf(startRow:endRow));

    alpha_mean = mean(alpha(startRow:endRow));

    port_mean = mean(ports(startRow:endRow,:),1);

    results(i,:) = [q_mean, alpha_mean, port_mean];

end

save('results.mat','results')

load('results.mat')


q=results(:,1);
alpha=results(:,2);
pressures=results(:,3:18); 

cp= pressures ./ q; 

locations=readmatrix('ClarkY14_PortLocations.xlsx'); 

x=locations(:,3); 
y=locations(:,4);

c=3.5; 

x_c= x/c;
y_c = y/c;

figure(1)
plot(x_c,y_c, 'bo-')

xlabel('Normalized Chord (x/c)')
ylabel('Normalized Thickness (y/c)')
title('Clark Y-14 Airfoil Geometry')
ylim([-0.4,0.5]) ;

grid on 

x_TE = x_c(10);

cp_TE = zeros(32,1)

for i=1:32

upper = interp1(x_c(8:9),cp(i,8:9),x_TE,'linear','extrap');
lower = interp1(x_c(11:12),cp(i,10:11),x_TE,'linear','extrap');

cp_TE(i)=(upper+lower)/2 ;
end

cp_results = [cp(:,1:9), cp_TE, cp(:,10:16)];

save('cp_results.mat','cp_results');



i = 1;


figure(2)

plot(x_c,cp_results(i,:),'bo-')


xlabel('Normalized Chord (x/c)')
ylabel('Pressure Coefficient (c_p)')


title(['Angle of Attack = ',num2str(results(i,2)),' degrees'])


set(gca,'YDir','reverse')

grid on



load("results.mat")
load("cp_results.mat")

alpha=results(:,2)

locations=readmatrix("ClarkY14_PortLocations.xlsx")

x=locations(:,3) ;
y=locations(:,4) ;

c=3.5 ;

x_c=x/c ;
y_c = y/c;



cn=zeros(32,1);


for i = 1:32

    cn(i) = -trapz(x_c,cp_results(i,:));

end



ca=zeros(32,1);


for i =1:32

    ca(i)=trapz(y_c,cp_results(i,:));

end



cl=cn.*cosd(alpha) - ca.*sind(alpha);


cd=cn.*sind(alpha) + ca.*cosd(alpha);


figure(3)

plot(alpha,cl,'bo-')

xlabel('Angle of Attack (degrees)')
ylabel('Lift Coefficient (c_l)')

title('Sectional Lift Coefficient vs. Angle of Attack')

grid on

figure(4)
plot(alpha,cd,'ro-')
xlabel('Angle of Attack (degrees)')
ylabel('Drag Coefficient (c_d)')
title('Sectional Drag Coefficient vs. Angle of Attack')
grid on

save('clcd_results.mat','cl','cd');