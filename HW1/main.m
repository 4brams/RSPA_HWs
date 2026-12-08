%init
clear all;
close all;
clc;

%config
points = [1, 3, 7, 11];

%read
data = readtable("SN_m_tot_V2.0.txt");
sizeofData = size(data);
sizeofData = sizeofData(1);

%handle data
sunSpotNum = int16(data.Var4);
period = datetime(data.Var1, data.Var2, 1);

fig1 = figure();
fig2 = figure();
for i = 1 : length(points) 
    figure(fig1);
    subplot(length(points), 1 , i);
    plot(period, movmean(sunSpotNum(:), points(i)));
    grid("on");
    xlabel("Time (year)");
    ylabel("Sunspot Number");
    title(sprintf("%d - Point Moving Average", points(i)))

    figure(fig2);
    hold on;
    plot(period, movmean(sunSpotNum(:), points(i)), "DisplayName", sprintf("%d-Point", points(i)));
end
hold off;
grid("on");
legend();
xlabel("Time (year)");
ylabel("Sunspot Number");
title("Sunspot Numbers");

%save
saveas(fig1, "figure1.png");
saveas(fig2, "figure2.png");