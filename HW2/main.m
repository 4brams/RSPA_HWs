close all;
clear all;
clc;

FILE_NAME = "SN_m_tot_V2.0.txt";
N = 2 ^ 11;
dt = 1;%month
points = [1, 5, 9, 13];

f = (-N / 2 : N / 2 - 1) / N / dt;

[sunspotNum, period] = readData(FILE_NAME);

fig1 = figure();
fig2 = figure();
fig3 = figure();

for i = 1 : length(points)
    t = period(floor(points(i) / 2) + 1 : length(period) - floor(points(i) / 2));
    filter = ones(points(i), 1) / points(i);
    F = fftshift(fft(filter, N));
    s = conv(sunspotNum, filter, "valid");
    S = fftshift(fft(s - mean(s), N)) / N;
    [~, idx] = max(abs(S));
    T = abs(1 / f(idx) / 12);

    figure(fig1);
    subplot(2, 2, i);
    plot(f, abs(S));
    grid on;
    xlim([-0.1, 0.1]);
    xlabel("Frequency (1 / month)");
    ylabel("|S(f)|");
    title(sprintf("%d - Point MA, T = %.4f year", points(i), T));

    figure(fig2);
    hold on;
    plot(f, F, "DisplayName", sprintf("%d - Point MA", points(i)));
    hold off;

    figure(fig3);
    subplot(length(points), 1, i);
    hold on;
    plot(period, sunspotNum, "DisplayName", "Original");
    plot(t, s, "DisplayName", sprintf("%d - Point MA", points(i)));
    hold off;
    grid on;
    legend();
    xlabel("Time (year)");
    ylabel("Number");
    title(sprintf("%d - Point MA", points(i)));
end

figure(fig1);
sgtitle(sprintf("Sunspot Number Spectrum\nNFFT = %d", N));
saveas(gcf, "figure1.png");
figure(fig2);
grid on;
legend();
xlabel("Frequency (1 / month)");
ylabel("Filter(f)");
title("System Response");
saveas(gcf, "figure2.png");
figure(fig3);
sgtitle("Smoothed Sunspot Numbers");
saveas(gcf, "figure3.png");