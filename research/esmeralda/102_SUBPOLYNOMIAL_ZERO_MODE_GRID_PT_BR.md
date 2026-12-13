# Etapa 102 — Modo zero em blocos subpolinomiais, para uma subfamília divergente de âncoras

13/12/2026. HEAD inicial 81196e0af205617c96c4c41cdc378012a7f57826 (101); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 97, 100, 101. Decisão: separar o modo zero do kernel e substituir a convolução de 101 pela aplicação direta do teorema de Matomäki–Radziwiłł de 2016 à função multiplicativa rugosa, aceitando uma faixa menor de âncoras. A faixa reduzida ainda carrega massa triangular divergente. A dedução não supõe RH, depende das estimativas anteriores explicitadas abaixo e requer revisão independente.

## 1. Enunciado

Ponha L=log log N, P0=log²(2N), a=1/1000, Z0=exp((log N)^a). Restrinja as âncoras de 101 a P0<p<q<=Z0, p,q primos, d=pq. Assintoticamente P0<Z0<Z=N^(1/L²). Mantenha as testemunhas ordenadas U,V, P^-(UV)>q, t=dUV livre de quadrados, e tau(x)=max(0,min(2log p,log d-|x|)). C_0(n;N), S_0(n;N) são exatamente os contrastes de 101 nesta subfamília com o peso w substituído por 1 (modo zero da série periódica, e não o kernel físico). Os multiplicadores são lambda(U)lambda(V) e lambda(V), respectivamente.

Para todo inteiro M com exp((log N)^(1/10)) <= M <= N^(1/2), I_j=[j,j+M), N<=j<=2N-M, H_I=(j+M)^2-j^2, demonstramos uniformemente em M, para F=C_0 ou S_0,

    (1/N) sum_j |sum_{n in I_j} F(n;N)|/H_I = o(1).                 (1)

A versão relaxada sem liberdade de quadrados tem majorante O((log N)^(-3/1000)). A restauração custa o(1). A escala mínima é subpolinomial, menor que N^theta para todo theta>0 fixo. Este resultado NÃO abrange os modos não nulos e NÃO melhora o teorema completo da etapa 101 para o kernel original.

## 2. Entrada analítica e média longa

Fonte primária: K. Matomäki, M. Radziwiłł, Multiplicative functions in short intervals, Annals of Mathematics 183 (2016), 1015–1056, DOI 10.4007/annals.2016.183.3.6, https://annals.math.princeton.edu/wp-content/uploads/annals-v183-n3-p06-p.pdf , Theorem 1 pp.1015–1016 (ambas as páginas conferidas visualmente nesta rodada). Para qualquer f multiplicativa real limitada por 1, 2<=h<=X, a média curta normalizada difere da média longa em [X,2X] por <=delta+C' log log h/log h, salvo O(X((log h)^(1/3)/(delta² h^(delta/25)) + 1/(delta²(log X)^(1/50)))) inícios inteiros em [X,2X]. Constantes absolutas; f e delta podem variar.

Aplicamos diretamente a f_q(v)=lambda(v) 1_{P^-(v)>q}, multiplicativa e real, sem expandir a rugosidade. A média longa é O_A((log N)^(-A)) uniformemente nos intervalos diádicos de escala X=N^(1-o(1)) usados abaixo: isto segue da etapa 100, (3), dividindo por X, com eta fixado pequeno. Se necessário use 4N no lugar de N em (3), pois q<=Z0 e todos os extremos abaixo estão entre N/(2Z0²) até uma constante multiplicativa e 16N. A prova de 100 se baseia em Ramachandra e Guth–Maynard, e é aqui reutilizada, não revalidada independentemente. Extremos inclusivos ou exclusivos custam O(1).

## 3. Novo transporte máximo por grade inteira

Fixe p,q,U, N/d<=U<=2N, D=dU, X=N²/D, Y=NM/D. Então N/(2d)<=X<=N, X=N^(1-o(1)). A banda de V em I_j está em (j²/D,(j+M)²/D], de comprimento <=4Y. Por camada 0<=s<2log p, tau>s corta essa banda por um único subintervalo. Precisamos de uma estimativa máxima, mas o teorema de 2016 não fornece diretamente máximo sobre subintervalos.

Ponha delta=(log N)^(-1/200), K=ceil(delta^-1), h=ceil(4Y/K), b_j=floor(j²/D). Toda banda está contida nos K intervalos inteiros consecutivos (b_j+kh,b_j+(k+1)h], 0<=k<K. Temos Kh~4Y, h<=X para N grande, e log h >= (log N)^(1/10)/2, uniformemente em M: basta Y>=M/(2d), log d<=2(log N)^a e log K=O(log log N). Também h>=2. Em particular log log h/log h=o(delta), h^(delta/25) cresce mais que qualquer potência de log N, e o conjunto excepcional do teorema citado tem cardinalidade O(X(log N)^(-1/100)) por faixa diádica. A média longa é desprezível.

Para cada k, os inícios b_j+kh percorrem uma faixa [X-O(1),5X+O(1)], coberta por um número absoluto de intervalos diádicos com escala comparável a X (arredondamento inteiro inofensivo). A multiplicidade de qualquer inteiro é <=1+floor(D/(2N))<=2N/X, pois ((j+1)^2-j²)/D>=2N/D. Logo a proporção de j excepcionais para ESTE k é O((log N)^(-1/100)), sem união sobre k. Para os excepcionais use a cota trivial h+1. Resulta

    (1/N) sum_j |sum_{b_j+kh<v<=b_j+(k+1)h} f_q(v)| << h delta.

O máximo sobre qualquer subintervalo J da banda é no máximo a soma dos módulos dos K intervalos completos MAIS 2h, pois só duas bordas parciais são necessárias. Portanto

    (1/N) sum_j sup_{J} |sum_{v in J} f_q(v)| << Y delta.         (2)

Isso vale mesmo quando vários j correspondem ao mesmo inteiro de início; não se confundem medidas contínuas e cardinalidades discretas. Não se precisa de conjunto bom comum entre k, U, p ou q.

## 4. Soma das âncoras e restauração

Trabalhe primeiro sem mu²(t)=1. A simetria U,V e multiplicatividade de lambda preservam os contrastes no conjunto original; o fator exterior em U tem módulo <=1. Integre as camadas de tau e use (2) para cada U. Pela soma harmônica em N/d<=U<=2N, a média dos módulos dos contrastes agregados relaxados é

    << NM delta sum_{P0<p<q<=Z0} log p log(2d)/(pq)
    << NM delta (log Z0)^2
    = O(NM (log N)^(-3/1000)).

Na segunda desigualdade, log(2d)<=3log q e sum_{p<=z} log p/p=O(log z) por TNP/soma parcial. A restrição a Z0, e não o Z integral de 101, é essencial para absorver o custo. H_I~NM.

Restaure mu²(t)=1 pela cota de defeitos de 97, seção 4, com peso 1: a parcela de r pequeno é dominada por H sum_{q>P0}(log q)^2/q², somando inclusive todos os inteiros q, pois sum_{p<q}log p/p=O(log q) e sum_{r>q}r^-2=O(1/q). Isto é O(H (log P0)^2/P0)=o(H). O erro de discrepância e o defeito de quadrados grandes têm economia de potência como em 97. A mesma prova vale uniformemente para N<=n<2N com nossos cortes P0,Z0 (menores que o Z anterior), sem exigir uma assíntota inferior para a subfamília. Os t quadrados são impossíveis nas testemunhas rugosas pois p,q ocorrem uma única vez. Isso prova (1). Não tratamos o R_Q dos quadrados próprios da inversão.

## 5. A subfamília não é assintoticamente desprezível

A contagem bilateral de 97 (3)–(4), agora com peso 1 e Z0, dá para a massa positiva triangular B_0 desta subfamília, uniformemente por janela,

    B_0/H ~ 2 exp(-2 gamma) a log log N.

Com efeito, a mesma avaliação por Mertens/TNP dá sum_{P0<p<=Z0}1/p=log log Z0-log log P0+O(1)=a L-O(log L). Os erros de 97 continuam o(H), e a restauração dos defeitos é o(H). A proporção par da massa em quase todos os blocos é obtida por (B_0+C_0)/2; como C_0=o(H_I) em densidade, a massa par agregada é ~exp(-2 gamma) a H_I L. O contraste S_0 continua assinado. Esta é uma subfamília divergente da obstrução triangular, mas não a faixa completa.

## 6. Obstáculo e limites

A versão relativa de Matomäki–Radziwiłł, Multiplicative functions in short intervals II, arXiv:2007.04290v1, Definition 1.8 e (12), p.7, https://arxiv.org/pdf/2007.04290 (página conferida visualmente), exige não-anulação uniforme em intervalos de primos. Para f_q não vale com alpha>0 fixo: tome w=sqrt(q), z=q; lado esquerdo zero, enquanto sum_{w<p<=q}1/p tende a log 2 e O(1/log w) tende a zero. Logo não se pode simplesmente obter uma estimativa relativa pela densidade rugosa usando esse teorema. A alternativa de 2016 acima evita essa hipótese ao custo do corte Z0.

Próxima frente: obter cancelamento dos modos não nulos em escalas subpolinomiais ou controle relativo do modo zero para toda a faixa Z. Não se demonstrou controle pontual, uniformidade em Q, cota E_Q/H<2, originalidade científica, revisão independente ou certificação Lean. Legendre e RH permanecem em aberto.

## 7. Testes

Executado efetivamente o corpo run de rough_zero_mode_grid_test.js em V8 antes de publicar o código:
    {"rows":311568,"cells":1142416,"multiplicities":486343,"maxChecks":311568,"layerChecks":934704}

Cobertura de bandas, multiplicidade de inícios, desigualdade do máximo (via amplitude dos prefixos) e subintervalos aleatórios com coeficientes em {-1,0,1}. Inteiros exatos em Number abaixo de 2^53, parâmetros artificiais pequenos. Os testes não simulam a escala assintótica de Z0, não provam cancelamento de Liouville e não certificam o teorema externo nem Lean. Código e nota publicados em commits sequenciais sem force; sem merge, PR upstream, build remoto oneroso solicitado ou despesa externa.
