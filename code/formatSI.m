function tex_str = formatSI(wartosc, jednostka)
    if wartosc == 0
        tex_str = sprintf('0 %s', jednostka);
        return;
    end
    
    % Wyliczenie rzędu wielkości (wielokrotności 3)
    rzad = floor(log10(abs(wartosc)) / 3) * 3;
    nowa_wartosc = wartosc / 10^rzad;
    
    % Dobór przedrostka
    switch rzad
        case 12, przedrostek = 'T';
        case 9, przedrostek = 'G';
        case 6, przedrostek = 'M';
        case 3, przedrostek = 'k';
        case 0, przedrostek = '';
        case -3, przedrostek = 'm';
        case -6, przedrostek = '\mu '; % Komenda dla LaTeXa
        case -9, przedrostek = 'n';
        case -12, przedrostek = 'p';
        case -15, przedrostek = 'f';
        otherwise
            % Jeśli wyjdzie poza skalę, dajemy zwykły zapis naukowy
            tex_str = sprintf('%.2f \\cdot 10^{%d} %s', nowa_wartosc, rzad, jednostka);
            return;
    end
    
    tex_str = sprintf('%.2f %s%s', nowa_wartosc, przedrostek, jednostka);
end