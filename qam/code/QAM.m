%% QAM系统仿真主程序
% 功能：完成8QAM和16QAM的调制、加噪、接收星座图、时域示意图和误码率分析

clc;
clear;
close all;

%% 参数设置
M8 = 8;
M16 = 16;
numSymbols = 10000;
snrPlot = 18;
EbN0_dB = 0:2:18;

%% 8QAM星座点
% 这里用8个离散点构造一个简单的8QAM星座
constellation8 = [-3-1i, -3+1i, -1-1i, -1+1i, 1-1i, 1+1i, 3-1i, 3+1i];
constellation8 = constellation8 / sqrt(mean(abs(constellation8).^2));

%% 16QAM星座点
levels16 = [-3 -1 1 3];
[I16, Q16] = meshgrid(levels16, levels16);
constellation16 = (I16(:) + 1i * Q16(:)).';
constellation16 = constellation16 / sqrt(mean(abs(constellation16).^2));

%% 发送端星座图
figure('Name', '8QAM发送端星座图');
scatter(real(constellation8), imag(constellation8), 60, 'filled');
title('8QAM 发送端星座图');
xlabel('I'); ylabel('Q');
axis equal; grid on;

figure('Name', '16QAM发送端星座图');
scatter(real(constellation16), imag(constellation16), 60, 'filled');
title('16QAM 发送端星座图');
xlabel('I'); ylabel('Q');
axis equal; grid on;

%% 随机数据生成与调制
data8 = randi([0 M8-1], 1, numSymbols);
data16 = randi([0 M16-1], 1, numSymbols);

tx8 = constellation8(data8 + 1);
tx16 = constellation16(data16 + 1);

%% 18 dB接收星座图
rx8_plot = awgn(tx8, snrPlot, 'measured');
rx16_plot = awgn(tx16, snrPlot, 'measured');

figure('Name', '8QAM接收星座图');
scatter(real(rx8_plot), imag(rx8_plot), 8, '.');
title('8QAM 接收星座图 (18 dB)');
xlabel('I'); ylabel('Q');
axis equal; grid on;

figure('Name', '16QAM接收星座图');
scatter(real(rx16_plot), imag(rx16_plot), 8, '.');
title('16QAM 接收星座图 (18 dB)');
xlabel('I'); ylabel('Q');
axis equal; grid on;

%% 眼图
% 用简单的脉冲成形和手工叠加方式画眼图，避免对工具箱实现过于依赖
sps = 8;
span = 6;
pulse = ones(1, sps);

tx8_wave = upfirdn(real(tx8), pulse, sps);
tx16_wave = upfirdn(real(tx16), pulse, sps);

noise8_wave = awgn(tx8_wave, snrPlot, 'measured');
noise16_wave = awgn(tx16_wave, snrPlot, 'measured');

figure('Name', '8QAM眼图');
plot_eye(tx8_wave, sps, '8QAM 眼图');

figure('Name', '8QAM加噪眼图');
plot_eye(noise8_wave, sps, '8QAM 加噪后眼图');

figure('Name', '16QAM眼图');
plot_eye(tx16_wave, sps, '16QAM 眼图');

figure('Name', '16QAM加噪眼图');
plot_eye(noise16_wave, sps, '16QAM 加噪后眼图');

%% 误码率分析
ber8 = zeros(size(EbN0_dB));
ber16 = zeros(size(EbN0_dB));
qer8 = zeros(size(EbN0_dB));
qer16 = zeros(size(EbN0_dB));
ber16Theory = zeros(size(EbN0_dB));

for idx = 1:length(EbN0_dB)
    EbN0 = 10^(EbN0_dB(idx) / 10);

    % 8QAM
    snr8 = EbN0 * log2(M8);
    rx8 = awgn(tx8, 10*log10(snr8), 'measured');
    demod8 = zeros(1, numSymbols);
    for k = 1:numSymbols
        [~, demod8(k)] = min(abs(rx8(k) - constellation8));
    end
    demod8 = demod8 - 1;
    [~, ber8(idx)] = biterr(data8, demod8, log2(M8));
    qer8(idx) = mean(data8 ~= demod8);

    % 16QAM
    snr16 = EbN0 * log2(M16);
    rx16 = awgn(tx16, 10*log10(snr16), 'measured');
    demod16 = qamdemod(rx16, M16, 'UnitAveragePower', true);
    [~, ber16(idx)] = biterr(data16, demod16, log2(M16));
    qer16(idx) = mean(data16 ~= demod16);

    % 16QAM理论值
    ber16Theory(idx) = 3/4 * erfc(sqrt(4*EbN0/5));
end

figure('Name', 'BER曲线');
semilogy(EbN0_dB, ber8, 'ro-', 'LineWidth', 1.5); hold on;
semilogy(EbN0_dB, ber16, 'bs-', 'LineWidth', 1.5);
semilogy(EbN0_dB, ber16Theory, 'g--', 'LineWidth', 1.5);
grid on;
xlabel('Eb/N0 (dB)');
ylabel('Bit Error Rate');
title('8QAM与16QAM BER曲线');
legend('8QAM 仿真', '16QAM 仿真', '16QAM 理论', 'Location', 'southwest');
axis([0 18 1e-5 1]);

figure('Name', 'QER曲线');
semilogy(EbN0_dB, qer8, 'ro-', 'LineWidth', 1.5); hold on;
semilogy(EbN0_dB, qer16, 'bs-', 'LineWidth', 1.5);
grid on;
xlabel('Eb/N0 (dB)');
ylabel('Symbol Error Rate');
title('8QAM与16QAM QER曲线');
legend('8QAM 仿真', '16QAM 仿真', 'Location', 'southwest');
axis([0 18 1e-5 1]);

function plot_eye(signal, sps, ttl)
    ntraces = 40;
    hold on;
    for k = 1:ntraces
        startIdx = 1 + (k-1)*sps;
        stopIdx = startIdx + 2*sps - 1;
        if stopIdx <= length(signal)
            seg = signal(startIdx:stopIdx);
            plot(0:length(seg)-1, seg, 'b');
        end
    end
    grid on;
    title(ttl);
    xlabel('Sample');
    ylabel('Amplitude');
    hold off;
end
