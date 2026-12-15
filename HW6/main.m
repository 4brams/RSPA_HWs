%init
close all;
clear all;
clc;

%func
function n = noise(s, r)
    s = sort(s, "ascend");
    n = mean(s(1 : floor(length(s) * r)));
end

function p = mean_power(Sxx)
    p = sum(Sxx) / length(Sxx);
end

function v = mean_doppler_velocity(Sxx, P_noise, V)
    S_clean = max(Sxx - P_noise, 0);
    
    numerator = sum(S_clean .* V);
    denominator = sum(S_clean);
    
    v = numerator ./ denominator;
    v(denominator == 0) = NaN;
end

function sigma = mean_spectral_width(Sxx, P_noise, V, mu)
    S_clean = max(Sxx - P_noise, 0);

    numerator = sum(S_clean .* (V - mu) .^ 2);
    denominator = sum(S_clean);
    
    sigma = sqrt(numerator ./ denominator);
end

function x(name, s, dt, NFFT, fff)
    disp(name);
    fs = 1 / dt;
    
    f = (- NFFT / 2 : NFFT / 2 - 1) / NFFT * fs;
    df = f(2) - f(1);
    S = fftshift(fft(s, NFFT)) / NFFT;
    Sxx = S .* conj(S);
    
    fig1 = figure;
    subplot(2, 1, 1);
    plot(f, abs(Sxx), "DisplayName", "Spectrum");
    grid on;
    xlim([-5, 5]);
    xlabel("Frequency (Hz)");
    ylabel("Power (V^2)");
    subplot(2, 1, 2);
    plot(f, 10 * log10(abs(Sxx)), "DisplayName", "Spectrum");
    grid on;
    xlim([-5, 5]);
    xlabel("Frequency (Hz)");
    ylabel("Power (dB)");
    
    [r, lag] = xcorr(s, "unbiased");
    lag = lag * dt;
    
    figure();
    subplot(2, 1, 1);
    plot(lag, real(r));
    grid on;
    xlim([-5, 5]);
    xlabel("Lag (s)");
    ylabel("Amplitude");
    title("Autocorrelation");
    subplot(2, 1, 2);
    plot(lag, atan2d(imag(r), real(r)));
    grid on;
    xlim([-5, 5]);
    xlabel("Lag (s)");
    ylabel("Phase (deg)");
    title("Phase");
    saveas(gcf, sprintf("%s_2.png", name));
    
    absr = abs(r);
    p_total = absr(lag == 0);
    p_sigal = (absr(lag == dt) + absr(lag == -dt)) / 2;
    p_noise = p_total - p_sigal;
    snr = p_sigal / p_noise;
    
    disp("Autocorrelation:")
    fprintf("Total Power\t: %.3f dB,\nNoise Power\t: %.3f dB,\nSignal Power\t: %.3f dB,\nSNR\t\t: %.3f dB\n\n", 10 * log10(p_total), 10 * log10(p_sigal), 10 * log10(p_noise), 10 * log10(snr));
    
    disp("Moment Method:")
    p_noise = noise(Sxx, 0.35);
    
    halfWindow = 2 * df;
    
    fitted = p_noise * ones(1, NFFT);
    for ff = fff
        window = (f > ff - halfWindow & f < ff + halfWindow);
        p_total = mean_power(Sxx(window));
        mu = mean_doppler_velocity(Sxx(window), p_noise, f(window));
        sigma = mean_spectral_width(Sxx(window), p_noise, f(window), mu);
    
        fprintf("At %.3f Hz\n", ff);
    
        p_sigal = p_total - p_noise;
        snr = p_sigal / p_noise;
    
        fprintf("Mean Power\t\t: %.3f dB,\nMean Noise Power\t: %.3f dB,\nMean Signal Power\t: %.3f dB,\nSNR\t\t\t: %.3f dB,\n", 10 * log10(p_total), 10 * log10(p_sigal), 10 * log10(p_noise), 10 * log10(snr));
    
        nBins = nnz(window);
        fitted = fitted + p_sigal * nBins * df .* exp(-0.5 * ((f - mu) ./ sigma).^2) ./ (sigma * sqrt(2 * pi));
    
        fprintf("RMSE\t\t\t: %.5f\n\n", rmse(Sxx(window), fitted(window)));
    end
    
    figure(fig1);
    subplot(2, 1, 1);
    hold on;
    plot(f, fitted, "DisplayName", "Gaussian Fit");
    hold off;
    legend();
    subplot(2, 1, 2);
    hold on;
    plot(f, 10 * log10(fitted), "DisplayName", "Gaussian Fit");
    hold off;
    legend();
    sgtitle(sprintf("Power Spectrum, NFFT = %d", NFFT));
    saveas(gcf, sprintf("%s_1.png", name));
end

%Q1
N = 2 ^ 9;
NFFT = 2 ^ 11;
A = 5;
B = 2;
f1 = 1;
f2 = -3;
fs = 50;
dt = 1 / fs;

t = 0 : dt : (N - 1) * dt;
n = 1 * randn(1, N);
s = (A * cos(2 * pi * f2 * t) + B * cos(2 * pi * f1 * t) + n) + 1i * (A * sin(2 * pi * f2 * t) + B * cos(2 * pi * f1 * t) + n);

x("Q1", s, dt, NFFT, [-f1, f1, -f2, f2]);


%Q2
f3 = -0.5;

n = 2 * randn(1, N);
s = (A * cos(2 * pi * f3 * t) + n) + 1i * (A * sin(2 * pi * f3 * t) + n);

x("Q2", s, dt, NFFT, [-f3, f3]);

%Q3
n1 = 2 * randn(1, N);
n2 = 2 * randn(1, N);
s = (A * cos(2 * pi * f3 * t) + n1) + 1i * (B * sin(2 * pi * f3 * t) + n2);

x("Q3", s, dt, NFFT, [-f1, f1, -f2, f2, -f3, f3]);
%}