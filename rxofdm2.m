function [rx_bits, conf] = rxofdm2(rx_signal, conf)
    % RXOFDM1  OFDM RX with SC preamble + training, using resampling.
    %
    %  - Same frame structure / equalization strategy as your old `rx`.
    %  - Uses ofdm_rx_resampling() to go from audio fs to fs_ofdm,
    %    then FFT at length N.

    fs   = conf.f_s;
    fc   = conf.f_c;
    N    = conf.ofdm.ncarrier;
    CP   = conf.ofdm.cplen;
    M    = conf.modulation_order;
    total_syms = conf.nsym + conf.num_training;

    % ===== Downconvert to complex baseband =====
    Ts   = 1/fs;
    t    = (0:length(rx_signal)-1).' * Ts;
    lo   = exp(-1j * 2 * pi * fc * t);
    rx_bb = rx_signal(:) .* lo;

    % ===== Lowpass filter =====
    if isfield(conf, 'bw')
        f_cut = 1.05 * conf.bw;
    else
        f_cut = 1.05 * conf.ofdm.bandwidth;
    end
    rx_lp = 2 * ofdmlowpass(rx_bb, conf, f_cut);

    % ===== Matched filter for preamble + frame sync =====
    if isfield(conf, 'os_factor_preamble')
        os_pre = conf.os_factor_preamble;
    else
        os_pre = conf.sc.os_factor;
        conf.os_factor_preamble = os_pre;
    end
    roll_off     = 0.22;
    rx_filterlen = 10 * os_pre;
    pulse        = rrc(os_pre, roll_off, rx_filterlen);

    rx_rrc = conv(rx_lp, pulse, 'same');

    start = frame_sync(rx_rrc, conf);
    if start == -1
        rx_bits = -1;
        return;
    end

    % IMPORTANT: frame_sync in your old code already returns the start
    % of the OFDM block (after preamble), so we cut FROM `start`.
    L_audio = conf.ofdm.L_audio;
    last    = start + L_audio - 1;
    if last > length(rx_lp)
        rx_bits = -1;
        return;
    end
    ofdm_block_audio = rx_lp(start:last);

    % ===== Resample back to OFDM baseband fs_ofdm =====
    rx_ofdm_bb = ofdm_rx_resampling(ofdm_block_audio, conf);
    L_base      = conf.ofdm.L_base;

    % Force exact length L_base
    if length(rx_ofdm_bb) < L_base
        rx_ofdm_bb(end+1:L_base) = 0;
    elseif length(rx_ofdm_bb) > L_base
        rx_ofdm_bb = rx_ofdm_bb(1:L_base);
    end

    % ===== Reshape, remove CP =====
    ofdm_time_cp = reshape(rx_ofdm_bb, N+CP, total_syms);
    ofdm_time    = ofdm_time_cp(CP+1:end, :);   % N x total_syms

    % ===== FFT per OFDM symbol =====
    rxsymbol_ofdm = fft(ofdm_time, N, 1);       % N x total_syms

    % ===== Equalization (same as old rx) =====
    rxsymbol_eq = zeros(size(rxsymbol_ofdm));
    H           = zeros(conf.num_training, N);

    training = conf.training(:);
    if numel(training) ~= N
        error('conf.training must have length N = %d', N);
    end

    for i = 1:conf.num_training
        tr_col = 1 + (i-1) * conf.freq_training;

        % Channel estimate on this training symbol
        H(i,:) = (rxsymbol_ofdm(:, tr_col).') ./ (training.');

        if i == conf.num_training
            end_ind = total_syms;
        else
            end_ind = i * conf.freq_training;
        end
        start_ind = tr_col;

        Heff = H(i,:).';
        rxsymbol_eq(:, start_ind:end_ind) = ...
            rxsymbol_ofdm(:, start_ind:end_ind) ./ Heff;

        % Optional: same phase tracking block as your old code
        if isfield(conf, 'phase_tracking') && conf.phase_tracking == 1
            theta_hat = zeros(N, end_ind-start_ind+1);
            for k = start_ind+1:end_ind
                deltaTheta_all = 1/4 * angle(-rxsymbol_eq(:,k).^4) + pi/2*(-1:4);
                [~, idx] = min(abs(deltaTheta_all - theta_hat(:,k-start_ind+1)),[],2);
                idxvec = (0:N-1) * 6 + idx.';
                deltaTheta_all = deltaTheta_all.';
                theta = deltaTheta_all(idxvec).';
                theta_hat(:, k+1-start_ind+1) = ...
                    mod(conf.alpha*theta + conf.beta*theta_hat(:,k-start_ind+1), 2*pi);
                rxsymbol_eq(:, k) = rxsymbol_eq(:,k) .* ...
                    exp(-1j * theta_hat(:,k+1-start_ind+1));
            end
        end
    end

    % ===== Remove training symbols =====
    rxsymbol_eq(:, 1:conf.freq_training:end) = [];
    data_vec = rxsymbol_eq(:);

    % ===== QPSK detection =====
    const = conf.constalation(:).';   % 1 x 4
    Mconst = numel(const);

    diff_mat = data_vec * ones(1, Mconst) - ones(length(data_vec), 1) * const;
    [~, ind] = min(abs(diff_mat), [], 2);   % nearest constellation point

    % ===== Symbol indices → bits (same logic as old tx) =====
    bit_matrix = de2bi(ind - 1, M, 'left-msb');   % [#syms x M]
    rx_bits    = bit_matrix(:);                  % column vector
end
