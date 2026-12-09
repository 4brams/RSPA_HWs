%init
close all;
clear all;
clc;

%load
load radar_data.mat;

%val
channel = 1;

fig1 = figure;

i = 1;
for gate = [10, 50, 90, 130]
    figure(fig1);
    subplot(4, 2, i * 2 - 1)
    hold on;
    plot(T, squeeze(real(IQ(channel, gate, :))), "DisplayName", "I");
    plot(T, squeeze(imag(IQ(channel, gate, :))), "DisplayName", "Q");
    hold off;
    grid on;
    %xlim([min(T), max(T)]);
    xlim([0, 20]);
    legend();
    title(sprintf("IQ(t), Channel:%d, Range: %.2f (km)", channel, R(gate)));
    xlabel("Time (s)");
    ylabel("Amp. (V)");

    subplot(4, 2, i * 2)
    scatter(squeeze(real(IQ(1, gate, :))), squeeze(imag(IQ(1, gate, :))), 1, "filled");
    axis equal;
    grid on;
    xlim([-800, 800]);
    ylim([-800, 800]);
    title(sprintf("IQ Scatter Plot, Channel:%d, Range: %.2f (km)", channel, R(gate)));
    xlabel("I");
    ylabel("Q");
    i = i + 1;
end

%save
saveas(fig1, "Q2_1.png");