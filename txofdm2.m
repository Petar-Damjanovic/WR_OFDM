function [txsignal, conf] = txofdm2(txbits, conf)
    % TXOFDM1  OFDM TX with SC preamble + training, using resampling.
    %
    %  - Same bit mapping / training layout as your old `tx`.
    %  - IFFT at OFDM baseband (fs_ofdm = conf.ofdm.bandwidth)
    %  - ofdm_tx_resampling() to go to audio rate conf.f_s

    % ===== Basic params =====
    N    = conf.ofdm.ncarrier;      % # subcarriers
    CP   = conf.ofdm.cplen;         % CP length (OFDM samples)
    fs   = conf.f_s;
    fc   = conf.f_c;
    M    = conf.modulation_order;   % bits per symbol (2 for QPSK)

    if mod(conf.nbits, M*N) ~= 0
        error('conf.nbits must be a multiple of M * N.');
    end
    num_data_syms = conf.nbits / (M * N);
    conf.nsym     = num_data_syms;   % keep old naming alive

    % Training configuration (same interface as old code)
    if ~isfield(conf, 'num_training')
        conf.num_training = 1;      % default: 1 training symbol
    end
    if ~isfield(conf, 'freq_training')
        conf.freq_training = conf.train_freq;   % from your main
    end
    total_syms = conf.nsym + conf.num_training;

    % ===== Preamble (same idea as old) =====
    if isfield(conf, 'npreamble')
        npreamble = conf.npreamble;
    else
        npreamble = conf.sc.nsyms;
        conf.npreamble = npreamble;
    end
    if isfield(conf, 'os_factor_preamble')
        os_pre = conf.os_factor_preamble;
    else
        os_pre = conf.sc.os_factor;
        conf.os_factor_preamble = os_pre;
    end

    % Preamble bits and BPSK mapping
    preamble_bits = lfsr_framesync(npreamble);
    bpsk_preamble = 1 - 2 * preamble_bits;   % +/-1

    % RRC pulse for preamble
    roll_off    = 0.22;
    tx_filterlen= 10 * os_pre;
    pulse       = rrc(os_pre, roll_off, tx_filterlen);

    pre_ups     = upsample(bpsk_preamble, os_pre);
    preamble_bb = conv(pre_ups, pulse, 'same');

    % ===== QPSK mapping – same pattern as old tx() =====
    % Each ROW of bit_matrix is one symbol's bits.
    bit_matrix   = reshape(txbits, conf.nbits/M, M);  % [#syms x M]
    sym_indices  = bi2de(bit_matrix, 'left-msb') + 1; % 1..4
    qpsk_symbols = conf.constalation(sym_indices).';  % column vector

    % ===== Build frequency-domain OFDM grid with training =====
    ofdm_symbols = zeros(N, total_syms);

    % Training symbol (BPSK per subcarrier)
    if isfield(conf, 'training')
        training = conf.training(:);
        if numel(training) ~= N
            error('conf.training must have length N = %d', N);
        end
    else
        tr_bits  = randi([0 1], N, 1);
        training = 1 - 2 * tr_bits;       % +/-1
        conf.training = training;
    end

    training_symbols = repmat(training, 1, conf.num_training);
    ofdm_symbols(:, 1:conf.freq_training:end) = training_symbols;

    % Fill all NON-training positions with QPSK data symbols
    mask_data = (ofdm_symbols ~= training);   % implicit expansion over rows
    if nnz(mask_data) ~= N*conf.nsym
        error('Mask for data subcarriers has wrong size.');
    end
    ofdm_symbols(mask_data) = qpsk_symbols(:);

    % ===== IFFT + CP at OFDM baseband fs_ofdm =====
    fs_ofdm = conf.ofdm.bandwidth;      % from assignment: 2 kHz
    conf.ofdm.fs_ofdm = fs_ofdm;

    % Time-domain OFDM symbols, N x total_syms
    ofdm_time = ifft(ofdm_symbols, N, 1);

    % Add CP → (N+CP) x total_syms
    ofdm_time_cp          = zeros(N+CP, total_syms);
    ofdm_time_cp(CP+1:end,:) = ofdm_time;
    ofdm_time_cp(1:CP,  :)   = ofdm_time(end-CP+1:end,:);

    tx_ofdm_bb = ofdm_time_cp(:);          % serial, fs = fs_ofdm
    conf.ofdm.L_base  = length(tx_ofdm_bb);% for RX

    % ===== Resample OFDM from fs_ofdm → conf.f_s =====
    tx_ofdm_audio = ofdm_tx_resampling(tx_ofdm_bb, conf);
    conf.ofdm.L_audio = length(tx_ofdm_audio);

    % ===== Normalize powers & concatenate with preamble =====
    norm_preamble = preamble_bb / sqrt(mean(abs(preamble_bb).^2));
    norm_ofdm     = tx_ofdm_audio / sqrt(mean(abs(tx_ofdm_audio).^2));

    tx_baseband = [norm_preamble; norm_ofdm];

    % ===== Upconvert to passband =====
    Ts      = 1/fs;
    t       = (0:length(tx_baseband)-1).' * Ts;
    carrier = exp(1j * 2 * pi * fc * t);

    txsignal = real(tx_baseband .* carrier);
end
