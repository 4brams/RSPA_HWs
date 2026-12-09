%init
close all;
clear all;
clc;

%config
MA_points = [1, 3, 5, 7];

%read
load radar_data.mat;

%raw
figure();
for channel = 1 : (nch / 2)
    RTI = 20 * log10(abs(squeeze(IQ(channel, :, :))));

    subplot(2, 2, channel)
    imagesc(T, R, RTI);
    axis xy;
    colormap("jet");
    shading interp;
    c = colorbar;
    c.Label.String = 'dB';
    title("Channel: " + channel);
    xlabel("Time (s)");
    ylabel("Range (km)");
end

sgtitle("Raw RTI, Date: " + year_date_time);
saveas(gcf, "Q1_1.png");

%ma
figure();
channel = 1;

for i = 1:length(MA_points)
    RTI = 20 * log10(squeeze(movmean(abs(IQ(channel, :, :)), MA_points(i), 3)));

    subplot(2, 2, i);
    imagesc(T, R, RTI);
    axis xy;
    c = colorbar;
    c.Label.String = 'dB';
    colormap("jet");
    shading interp;
    title(MA_points(i) + "-MA");
    xlabel("Time (s)");
    ylabel("Range (km)");
end

sgtitle("RTI Moving Average, Channels: " + channel + ", Date: " + year_date_time);
saveas(gcf, "Q1_2.png");

%overlay
figure();
IQ_3 = squeeze(mean(abs(IQ), 1));
RTI = 20 * log10(IQ_3);

imagesc(T, R, RTI); 
axis xy;
c = colorbar;
c.Label.String = 'dB';
colormap("jet");
title("RTI, Channel: 1+2+3");
xlabel("Time (s)");
ylabel("Range (km)");

saveas(gcf, "Q1_3.png");
%}