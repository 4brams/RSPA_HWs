%init
close all;
clear all;
clc;

%config
NFFT = 2 ^ 10;
point = 5;

%read
load radar_data.mat;

%val
NCI = floor(ntrial / NFFT);
fs = 1 / t_res;
F = (-NFFT / 2 : NFFT / 2 - 1) / NFFT * fs;

D_raw = fftshift(fft(IQ, NFFT, 3), 3) / NFFT;
D_ma = fftshift(fft(movmean(IQ, point ,3), NFFT, 3), 3) / NFFT;
D_ci = zeros(nch / 2, nrg1 - 1, NFFT);

for i = 1 : NCI
    trialIndices = (i - 1) * NFFT + 1 : i * NFFT;
    D_ci = D_ci + fftshift(fft(IQ(:, :, trialIndices), NFFT, 3), 3) / NFFT;
end

D_raw(:, :, NFFT / 2 + 1) = (D_raw(:, :, NFFT / 2) + D_raw(:, :, NFFT / 2 + 2)) / 2;
D_ma(:, :, NFFT / 2 + 1) = (D_ma(:, :, NFFT / 2) + D_ma(:, :, NFFT / 2 + 2)) / 2;
D_ci(:, :, NFFT / 2 + 1) = (D_ci(:, :, NFFT / 2) + D_ci(:, :, NFFT / 2 + 2)) / 2;

fig1 = figure();
fig2 = figure();
fig3 = figure();

for channel = 1 : nch / 2
    figure(fig1);
    D = 10 * log10(squeeze(abs(D_raw(channel, :, :))));
    subplot(2, 2, channel)
    pcolor(F, R, D);
    colormap("jet");
    shading interp;
    c = colorbar;
    c.Label.String = 'dB';
    title("Channel: " + channel);
    xlabel("Frequency (Hz)");
    ylabel("Range (km)");

    figure(fig2);
    D = 10 * log10(squeeze(abs(D_ma(channel, :, :))));
    subplot(2, 2, channel)
    pcolor(F, R, D);
    colormap("jet");
    shading interp;
    c = colorbar;
    c.Label.String = 'dB';
    title("Channel: " + channel);
    xlabel("Frequency (Hz)");
    ylabel("Range (km)");

    figure(fig3);
    D = 10 * log10(squeeze(abs(D_ci(channel, :, :))));
    subplot(2, 2, channel)
    pcolor(F, R, D);
    colormap("jet");
    shading interp;
    c = colorbar;
    c.Label.String = 'dB';
    title("Channel: " + channel);
    xlabel("Frequency (Hz)");
    ylabel("Range (km)");
end

figure(fig1);
sgtitle(sprintf("RDI Raw, NFFT = %d, NCI = %d, Time = %s", NFFT, NCI, year_date_time));
saveas(gcf, "Q3_1.png");
figure(fig2);
sgtitle(sprintf("RDI Moving Average, NFFT = %d, NCI = %d, Time = %s", NFFT, NCI, year_date_time));
saveas(gcf, "Q3_2.png");
figure(fig3);
sgtitle(sprintf("RDI CI, NFFT = %d, NCI = %d, Time = %s", NFFT, NCI, year_date_time));
saveas(gcf, "Q3_3.png");