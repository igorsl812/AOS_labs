clc;
clear;
% close all;
%% формирование сетки

Nfft = 512;
Gi = 1/16;
K = 4; % коэф перекрытия 
all_sc = -Nfft/2 : Nfft/2 - 1; 
all_sc_shifted = all_sc+Nfft/2+1;
zero_sc = Nfft/2+1;

Gi_left = 1:(Nfft*Gi/2+1);
Gi_right = (Nfft-Nfft*Gi/2+1):Nfft;

pilot_sc = max(Gi_left):16:min(Gi_right)-1;

exc_sc = [Gi_left,Gi_right,zero_sc,pilot_sc];
Y_inf = all_sc_shifted(~ismember(all_sc_shifted,exc_sc));

%% Формирование парметров битов
M_inf = 16;
k_inf = log2(M_inf);
n_inf_bits = length(Y_inf);
M_pilot = 4;
k_pilot = log2(M_pilot);
n_pilot_bits = length(pilot_sc);

% Параметры фильтра-прототипа PHYDYAS и сетки FBMC
switch K
    case 2
        HkOneSided = sqrt(2)/2;
    case 3
        HkOneSided = [0.911438 0.411438];
    case 4
        HkOneSided = [0.971960 sqrt(2)/2 0.235147];
end
Hk = [fliplr(HkOneSided) 1 HkOneSided];

numGuards_fbmc = max(Gi_left); 
L_fbmc = Nfft - 2 * numGuards_fbmc; 
KF = K * Nfft;
KL = K * L_fbmc;
numBits_fbmc = k_inf * L_fbmc / 2;
delay_fbmc = 2 * K;

%% параметры кадра
CP_len = Nfft/4;
T_symb = 100e-6;
Fs = Nfft/T_symb;
N_symbs = 40;

%% канал 
SNR_vector = 1:10; 
BER_vector = zeros(1, length(SNR_vector));
BER_vector_fbmc = zeros(1, length(SNR_vector));

time_ofdm = 0; % счетчик времени работы OFDM
time_fbmc = 0; % счетчик времени работы FBMC

N_frames = 100;   
rng(1)
for idx_ber = 1:length(SNR_vector)
    SNR = SNR_vector(idx_ber);
    
    total_errors = 0;
    total_bits = 0;
    PAPR = [];
    
    total_errors_fbmc = 0;
    total_bits_fbmc = 0;
    PAPR_fbmc = [];

    for frame = 1:N_frames

        bits = randi([0,1],n_inf_bits*k_inf,N_symbs);
        qamsymb = qammod(bits,M_inf,'InputType', 'bit','UnitAveragePower', true);

        % Формируем матрицу переданных бит в нужном формате
        bits_dem = qamdemod(qamsymb.', 16,'OutputType', 'bit','UnitAveragePower', true);
        bits_dem_cut = bits_dem(1:k_inf*(N_symbs),:);

        t_start = tic;
        % формирование OFDM символа
        tx_fd_sig = zeros(N_symbs,Nfft);
        tx_fd_sig(:,Y_inf) = qamsymb.';
        OFDM_symb = ifft(ifftshift(tx_fd_sig,2),[],2);
        
        % добавление ЦП
        OFDM_symb_cp = [OFDM_symb(:,end-CP_len+1:end),OFDM_symb];

        % преобразование в один сигнал для передачи
        OFDM_vector = OFDM_symb_cp.';
        OFDM_vector = OFDM_vector(:);
        time_ofdm = time_ofdm + toc(t_start);

        % PAPR OFDM
        PAPR_current = (abs(OFDM_vector).^2) / mean(abs(OFDM_vector).^2);
        PAPR = [PAPR; 10*log10(PAPR_current)];

        % АБГШ OFDM
        Eb =  mean(abs(qammod(0:M_inf-1, M_inf)).^2) / log2(M_inf) / Nfft;
        N0 = Eb / 10^(SNR/10);
        sigma = sqrt(N0/2);
        noise = sigma*randn(size(OFDM_vector)) + 1j*sigma*randn(size(OFDM_vector));

        OFDM_noise = OFDM_vector+noise;

        % приемник OFDM
        t_start = tic;
        OFDM_clean = reshape(OFDM_noise,size(OFDM_symb_cp,2),size(OFDM_symb_cp,1)).';

        % удаление цп
        OFDM_rx = OFDM_clean(:,CP_len+1:end);

        % переход в частоты
        OFDM_rx_fd = fftshift(fft(OFDM_rx,[],2),2);
        
        % Извлечение данных
        rx_symbs = OFDM_rx_fd(:,Y_inf);
        rx_pilots = OFDM_rx_fd(:,pilot_sc);
        rx_data_demap = qamdemod(rx_symbs, 16,'OutputType', 'bit','UnitAveragePower', true);
        time_ofdm = time_ofdm + toc(t_start);
        
        % Считаем ошибки текущего фрейма OFDM
        [numErrors, ~] = biterr(bits_dem_cut(:), rx_data_demap(:));

        total_errors = total_errors + numErrors;
        total_bits = total_bits + numel(bits_dem_cut);
        
        %  Модулятор канал и демодулятор FBMC
        bits_fbmc = randi([0, 1], numBits_fbmc, N_symbs);
        dataSubCar = zeros(L_fbmc, 1);
        dataSubCarUp = zeros(KL, 1);
        txSigAll_fbmc = complex(zeros(KF, N_symbs));
        symBuf = complex(zeros(2*KF, 1));
        FBMC_stream = complex(zeros(KF + (N_symbs-1)*(Nfft/2), 1));
        
        t_start = tic;
        for symIdx = 1:N_symbs
            modData = qammod(bits_fbmc(:, symIdx), M_inf, 'InputType', 'Bit', 'UnitAveragePower', true);
            if rem(symIdx, 2) == 1
                dataSubCar(1:2:L_fbmc) = real(modData);
                dataSubCar(2:2:L_fbmc) = 1i * imag(modData);
            else
                dataSubCar(1:2:L_fbmc) = 1i * imag(modData);
                dataSubCar(2:2:L_fbmc) = real(modData);
            end
            
            dataSubCarUp(1:K:end) = dataSubCar;
            dataBitsUpPad = [zeros(numGuards_fbmc*K, 1); dataSubCarUp; zeros(numGuards_fbmc*K, 1)];
            X1 = filter(Hk, 1, dataBitsUpPad);
            X = [X1(K:end); zeros(K-1, 1)];
            
            txSymb = fftshift(ifft(X));
            
            start_idx = (symIdx - 1) * (Nfft/2) + 1;
            FBMC_stream(start_idx : start_idx + KF - 1) = FBMC_stream(start_idx : start_idx + KF - 1) + txSymb;
            
            symBuf = [symBuf(Nfft/2+1:end); complex(zeros(Nfft/2, 1))];
            symBuf(KF+(1:KF)) = symBuf(KF+(1:KF)) + txSymb;
            txSigAll_fbmc(:, symIdx) = symBuf(1:KF);
        end
        time_fbmc = time_fbmc + toc(t_start);
        
        % PAPR FBMC
        FBMC_steady = FBMC_stream(KF : end - KF);
        PAPR_curr_fbmc = (abs(FBMC_steady).^2) / mean(abs(FBMC_steady).^2);
        PAPR_fbmc = [PAPR_fbmc; 10*log10(PAPR_curr_fbmc)];
        
        % АБГШ FBMC 
        Eb_fbmc = mean(abs(qammod(0:M_inf-1, M_inf)).^2) / log2(M_inf) / Nfft;
        N0_fbmc = Eb_fbmc / 10^(SNR/10);
        sigma_fbmc = sqrt(N0_fbmc/2);
        
        % Приемник FBMC
        for symIdx = (delay_fbmc + 1):N_symbs
            rxSig = txSigAll_fbmc(:, symIdx);
            noise_fbmc = sigma_fbmc * randn(size(rxSig)) + 1j * sigma_fbmc * randn(size(rxSig));
            rxNsig = rxSig + noise_fbmc;
            
            t_start = tic;
            rxf = fft(fftshift(rxNsig));
            rxfmf = filter(Hk, 1, rxf);
            rxfmf = [rxfmf(K:end); zeros(K-1, 1)];
            rxfmfg = rxfmf(numGuards_fbmc*K+1 : end-numGuards_fbmc*K);
            
            origIdx = symIdx - delay_fbmc;
            if rem(origIdx, 2) == 1
                r1 = real(rxfmfg(1:2*K:end));
                r2 = imag(rxfmfg(K+1:2*K:end));
                rcomb = complex(r1, r2) / K;
            else
                r1 = imag(rxfmfg(1:2*K:end));
                r2 = real(rxfmfg(K+1:2*K:end));
                rcomb = complex(r2, r1) / K;
            end
            
            rxBits_fbmc = qamdemod(rcomb, M_inf, 'OutputType', 'Bit', 'UnitAveragePower', true);
            time_fbmc = time_fbmc + toc(t_start);
            
            [numErr_fbmc, ~] = biterr(bits_fbmc(:, origIdx), rxBits_fbmc);
            
            total_errors_fbmc = total_errors_fbmc + numErr_fbmc;
            total_bits_fbmc = total_bits_fbmc + numBits_fbmc;
        end
    end
    BER_vector(idx_ber) = total_errors / total_bits;
    BER_vector_fbmc(idx_ber) = total_errors_fbmc / total_bits_fbmc;
end

%% Характеристики фильтра-прототипа PHYDYAS
M_len = K * Nfft;
n_imp = 0:M_len-1;
t_norm = linspace(-1, 1, M_len);
h_imp = zeros(1, M_len);
for m = 1:K-1
    h_imp = h_imp + 2 * (-1)^m * HkOneSided(m) * cos(2 * pi * m * n_imp / M_len);
end
h_imp = 1 + h_imp;

figure
plot(t_norm, h_imp, 'LineWidth', 1.5);
grid on;
xlim([-1 1]);
ylim([-1 5]);
title('PHYDYAS, импульсная характеристика');
xlabel('t');
ylabel('g(t)');
legend(['K = ' num2str(K)]);

figure
N_fft_plot = 4096;
H_freq = fftshift(fft(h_imp, N_fft_plot));
f_norm = linspace(-0.5, 0.5, N_fft_plot);
plot(f_norm, 20*log10(abs(H_freq)/max(abs(H_freq)) + 1e-12), 'LineWidth', 1.2);
grid on;
xlim([-0.5 0.5]);
ylim([-80 5]);
title('PHYDYAS, частотная характеристика');
xlabel('f/Fs');
ylabel('|G(f)|, дБ');
legend(['K = ' num2str(K)]);

%% Рассчет PAPR и CCDF
X_db = 0:1:12; 
CCDF = zeros(length(X_db),1);
CCDF_fbmc = zeros(length(X_db),1);
for k=X_db
    CCDF(k+1) = mean(PAPR>k);
    CCDF_fbmc(k+1) = mean(PAPR_fbmc>k);
end
CCDF(CCDF==0) = 1e-5;
CCDF_fbmc(CCDF_fbmc==0) = 1e-5;

figure
semilogy(X_db, CCDF, 'b-o'); hold on;
semilogy(X_db, CCDF_fbmc, 'r-s');
grid on;
xlim([0 12])
ylim([1e-4 1])
xlabel('X, дБ');
ylabel('P(PAPR > X)');
legend('OFDM', ['FBMC-OQAM (K=' num2str(K) ')']);
title('CCDF пик-фактора');

%% спеткр
figure
pwelch(OFDM_vector, [], [], [], Fs, 'centered'); hold on;
FBMC_centered = FBMC_steady .* ((-1).^(0:length(FBMC_steady)-1).');
pwelch(FBMC_centered, [], [], [], Fs, 'centered');
legend('OFDM', ['FBMC-OQAM (K=' num2str(K) ')']);
title('Спектр мощности OFDM и FBMC-OQAM');

%% Теоретическая кривая 
EbN0_vector = SNR_vector - 10*log10(mean(abs(qammod(0:M_inf-1, M_inf)).^2));

% Теоретический BER для 16-QAM в канале АБГШ
BER_theory = berawgn(EbN0_vector, 'qam', M_inf);

% Построение графика
figure;
semilogy(SNR_vector, BER_vector_fbmc, 'g-s', 'LineWidth', 2, 'MarkerFaceColor', 'g');
hold on;
semilogy(SNR_vector, BER_theory, 'r:', 'LineWidth', 1.5);
hold off;
grid on;

xlim([min(SNR_vector), max(SNR_vector)]);
ylim([1e-4, 1]); 

xlabel('SNR, дБ');
ylabel('BER');
title(['Кривая помехоустойчивости FBMC-OQAM (K = ' num2str(K) ')']);
legend(['Экспериментальный BER (FBMC, K=' num2str(K) ')'], 'Теоретический BER', 'Location', 'SouthWest');

%% Сравнение вычислительной сложности

% Теория 
mult_ofdm = Nfft * log2(Nfft);
mult_fbmc = KF*log2(KF); 

% Практика 
t_ofdm_bit = time_ofdm / total_bits;
t_fbmc_bit = time_fbmc / total_bits_fbmc;

% Построение графиков
figure
subplot(1,2,1);
bar([t_ofdm_bit, t_fbmc_bit] * 1e6);
set(gca, 'XTickLabel', {'OFDM', ['FBMC (K=' num2str(K) ')']});
ylabel('Время на 1 бит, мкс');
title('Практическая сложность');
grid on;

subplot(1,2,2);
bar([mult_ofdm, mult_fbmc]);
set(gca, 'XTickLabel', {'OFDM', ['FBMC (K=' num2str(K) ')']});
ylabel('Комплексные умножения');
title('Теоретическая сложность');
grid on;
