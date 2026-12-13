# Etapa 101 — Cancelamento em quase todos os blocos de potência acima de 1/3, com o kernel original

13/12/2026. HEAD inicial 4a58bacafb6006cb5b53940d59c65c6a1edeaa8d (100), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 97 (seção 4), 98, 99 e 100. Decisão: aceitar uma exceção de densidade zero nos inícios dos blocos em troca de descer abaixo das barreiras 17/30 e 1/2 da etapa 100. Usamos a estimativa máxima de Möbius com fases polinomiais em quase todos os intervalos de Matomäki–Radziwiłł–Shao–Tao–Teräväinen (2026). Não se confunde o resultado novo com a cota para TODOS os blocos de 100. A dedução é incondicional quanto a RH, não usa 65/77, depende do controle positivo e dos defeitos de 97–99, e requer revisão independente.

## 1. Resultado

Mantenha exatamente as âncoras de 98–100: L=log log N, P0=log²(2N), Z=N^(1/L²), P0<p<q<=Z primos, d=pq. Testemunhas ordenadas (U,V) com P^-(UV)>q, t=dUV livre de quadrados; tau(x)=max(0,min(2log p,log d-|x|)). Para N<=n<2N, H_n=2n+1, v=(t-n²)/H_n, w(v)=30v²(1-v)² dentro da janela aberta. C_w e S_w são os contrastes das etapas 99–100, com multiplicadores lambda(U)lambda(V) e lambda(V), respectivamente. Por simetria, S_w é a contribuição assinada real do setor par restrito às âncoras; B_w^+=(B_w+C_w)/2.

Fixe 1/3<theta<1, M=floor(N^theta), I_j=[j,j+M) em bases inteiras, N<=j<=2N-M, H_I=(j+M)²-j². Para F=C_w ou S_w demonstramos

    (1/N) sum_{j=N}^{2N-M} |sum_{n in I_j} F(n;N)| / H_I = o_theta(1).    (1)

Em particular, para uma proporção 1-o(1) dos inícios, ambos os contrastes agregados são o(H_I). O enunciado em média de módulos é mais preciso que mera anulação da média assinada; para obter uma tolerância móvel use Markov com a raiz quadrada da média em (1). As etapas 97/99 dão B_w~2 exp(-2 gamma) H_n L uniformemente em n nessas âncoras; portanto a massa triangular par agregada continua ~exp(-2 gamma) H_I L em quase todos os blocos. Nenhuma afirmação no limiar theta=1/3, nem sobre janelas individuais, nem sobre Q arbitrário. O Q_* primorial das etapas 82/83 permanece inativo neste conjunto.

## 2. Möbius rugosa por convolução de inteiros suaves

No modelo relaxado (sem mu²(t)=1), substitua lambda(V) por mu(V), e lambda(U) por mu(U) no contraste C. Os coeficientes são de módulo <=1, coincidem no conjunto original; a diferença ao restaurar a liberdade de quadrados é dominada pelo defeito triangular positivo de 97/98, o(H_n) uniformemente por janela. De fato, não estamos trocando a paridade no conjunto original.

Se g_q(e)=1_{P^+(e)<=q}, incluindo g_q(1)=1, a identidade exata é

    f_q(v)=mu(v) 1_{P^-(v)>q} = sum_{e|v} g_q(e) mu(v/e).                (2)

Prova local: para primo l<=q e v=l^a, a soma de mu(l^(a-j)) sobre 0<=j<=a é 0 se a>=1, e 1 se a=0. Para l>q só e=1 no fator local. Multiplicatividade prova (2), inclusive para v não livre de quadrados. Esta convolução difere da expansão de Bonferroni com lambda de 100: os e podem conter potências de primos. A truncagem não é pontualmente pequena; vamos controlá-la em média.

Ponha E=N^(1/sqrt(L)), q<=Z, sigma=1/log q. Para N grande, sigma<=1/2. Por Rankin,

    sum_{e>E, g_q(e)=1} 1/e
      <= E^(-sigma) prod_{prime l<=q}(1-l^(-1+sigma))^(-1)
      << log(2q) exp(-L^(3/2))
      <<_A log^(-A) N                                             (3)

para todo A fixo. Justificativa do produto: Mertens dá prod_{l<=q}(1-1/l)^(-1)<<log(2q), sum_{l<=q}log l/l<<log(2q). O logaritmo da razão entre os dois produtos é O(sum_{l<=q}(l^sigma-1)/l)=O(sigma sum log l/l)=O(1), pois l^sigma<=e e l^(-1+sigma)<=2^(-1/2)<1. A razão log E/log q>=L^(3/2) domina A L. Também sum_{e<=E,g_q(e)=1}1/e<<log(2q). Estas são estimativas clássicas de Mertens (as entradas usadas em 97–100), não dependem da distribuição em janelas.

Fixe p,q e U em [N/d,2N], como decorre do suporte de tau. Para toda camada de tau, a banda de V é um subintervalo de

    j²/(dU)<V<=(j+M)²/(dU).

Para cada V, o número de inícios j com V na banda de produto é <=M+1, e V<=4N²/(dU). Assim, o erro médio em j ao substituir (2) por e<=E, para quaisquer multiplicadores de módulo <=1 no intervalo, é no máximo

    (1/N) sum_j sum_{V na banda} sum_{e|V,e>E} g_q(e)
    <= (M+1)/N sum_{e>E} g_q(e) floor(4N²/(dU e))
    <<_A NM/(dU log^A N).                                          (4)

Não há contagem de erros +1 para cada e longo: o piso global é <=4N²/(dUe), e a multiplicidade foi contada antes de dividir por N. A ordem das somas finitas justifica a desigualdade.

## 3. A entrada analítica e o transporte do conjunto excepcional

Fonte primária: K. Matomäki, M. Radziwiłł, X. Shao, T. Tao, J. Teräväinen, Higher uniformity of arithmetic functions in short intervals II. Almost all intervals, Invent. math. 244 (2026), 967–1091, publicado online 26/01/2026, DOI 10.1007/s00222-026-01408-6, https://link.springer.com/article/10.1007/s00222-026-01408-6 . PDF https://link.springer.com/content/pdf/10.1007/s00222-026-01408-6.pdf , p.970, (1.4) e Theorem 1.1(i), conferidos visualmente nesta rodada. A especialização ao círculo filtrado de grau fixo r com F(z)=exp(2pi i z) diz: para X^(1/3+eps)<=H<=X^(1-eps), fora de um conjunto de x em [X,2X] de medida O_(A,r,eps)(X log^(-A) X), vale

    sup_{P real, grau<=r} sup_{J intervalo contido em (x,x+H]}
        |sum_{v in J} mu(v) exp(2pi i P(v))| <= H log^(-A) X.        (5)

A versão original é mais forte, pois maximiza sobre progressões aritméticas, não só intervalos. A complexidade do círculo e de F é constante para r fixo. Usamos a supremacia sobre fases, não uma união de exceções para cada frequência.

Para e<=E com g_q(e)=1, ponha D=dUe, X=N²/D, Y=NM/D, x_j=j²/D, H=ceil(5Y+2). Pela geometria U>=N/d, temos N<=D<=2NdE=N^(1+o(1)), logo X=N^(1-o(1)), X<=N e Y=X M/N=N^(theta-o(1)). Escolha eps>0 suficientemente pequeno, dependendo de theta; (5) se aplica com H fixado para esta tripla (d,U,e), uniformemente em todas as três faixas diádicas [X/2,X], [X,2X], [2X,4X], pois log X~log N. Para cada j, o intervalo de V/e (renomeie o inteiro V/e por v) está em (x_j,(j+M)²/D], comprimento <=4Y.

A passagem de medida contínua de (5) para pontos x_j não é automática. Use as células

    C_j=[x_j-X/(2N),x_j].

São disjuntas porque x_(j+1)-x_j=(2j+1)/D>=2X/N; têm comprimento X/(2N)<=1/2. Estão em [X/2,4X]. Para todo x em C_j, (x,x+H] contém (x_j,(j+M)²/D], inclusive extremos permitidos, por H>=5Y+2 e Y->infinito. Se a célula não está inteiramente dentro do conjunto excepcional (a menos de conjuntos nulos), escolha um x bom; a cota (5) passa a valer para qualquer subintervalo de nossa banda e todas as fases. O número de células sem x bom é

    << (X log^(-A) N)/(X/(2N)) << N log^(-A) N.

Para essas células use a contagem trivial H+1. Portanto, uniformemente em e,d,U, a média em j da soma máxima absoluta de Möbius com qualquer fase polinomial de grau <=r em qualquer subintervalo da banda é O_(A,theta,r)(Y log^(-A) N). Não há necessidade de uma interseção comum de conjuntos bons entre diferentes e ou U: somamos as médias das normas por desigualdade triangular.

## 4. Todas as frequências do kernel, sem barreira 1/2 na média

A etapa 99 fornece w({sqrt(t)})=sum_{h in Z} c_h exp(2pi i h sqrt(t)), c_0=1, c_h=-720/(2pi h)^4 para h!=0. A série é absolutamente somável e sum_h |c_h|(1+|h|)<infinito. O erro na troca do kernel físico pelo periódico é O(1/N) vezes a massa triangular, logo O(M L)=o(NM) uniformemente pelos majorantes de 97–99.

Depois de escrever V=e v, a fase para cada U fixo é F_h(v)=h sqrt(D v). Fixe um inteiro r>=1 tal que (r+1)(1-theta)>1. Para v dentro da banda de j, aproxime por seu polinômio de Taylor de grau r em x_j. As derivadas de ordem r+1 são O_r(|h| N X^(-r-1)); o deslocamento é <=4Y. O resto em módulo é

    <<_r |h| N (M/N)^(r+1) = O_r(|h| N^(-eta)), 
    eta=(r+1)(1-theta)-1>0.                                      (6)

Assim a soma exponencial difere da soma com fase polinomial por O_r((Y+1)|h| N^(-eta)), usando |exp(2pi ia)-exp(2pi ib)|<=2pi |a-b|. Para h=0 é exata. A estimativa (5), máxima e uniforme sobre P, com o transporte de células da seção 3, dá para cada h, após média em j, a cota

    <<_(A,theta) Y[log^(-A) N+|h| N^(-eta)].

Some e<=E usando sum g_q(e)/e<<log(2q). Some frequências com |c_h|, e trate a cauda da convolução por (4). A série de Fourier não exige um corte dependente de N: ambas as normas ponderadas convergem, e em cada N as somas aritméticas são finitas. O ganho arbitrário em log sobrevive, por (6), para theta fixo. Integre as camadas de tau em 0<=s<2log p: a condição tau>s corta V por um único subintervalo da banda do produto, precisamente o máximo coberto por (5). O fator exterior em U (rugosidade e, em C, mu(U)) tem módulo <=1. Obtemos para a média em j do módulo de cada contraste relaxado com kernel periódico

    <<_(A,theta) NM log^(-A) N 
                   sum_{P0<p<q<=Z} [log p log(2q) log(2d)]/(pq).

Usamos sum_{N/d<=U<=2N}1/U<<log(2d); a integração em s custa 2log p. Pela soma de Mertens a soma final é O(log³ N (1+L)²); com A aumentado, a média relaxada é O_(B,theta)(NM log^(-B) N) para qualquer B fixo. Restaurações do kernel e da liberdade de quadrados custam o(NM) (uniformemente por bloco, seção 2; âncoras fixadas como em 98). Isso prova (1), pois H_I~NM. Os quadrados internos não surgem nas testemunhas rugosas originais/relaxadas, visto que p,q têm expoente exatamente 1; de todo modo o kernel periódico vale zero nos quadrados. Não estamos controlando o termo R_Q dos quadrados próprios da inversão 35/40.

## 5. Alcance e limites

Etapa 100: todos os blocos de comprimento >=N^theta, theta>17/30. Etapa 101: quase todos os inícios, comprimento floor(N^theta), para theta>1/3 (theta<1), inclusive 0.34, preservando o kernel e os dois contrastes. Por exemplo, em theta=0.4, r=1 basta; em theta=0.8, grau 5 basta. Esta é uma extensão em média de módulos, não melhora a cota uniforme de 100. Não se demonstrou cancelamento para o comprimento N^0.33 nem se transferiu de quase todos os blocos a todos os inícios. O custo logarítmico da convolução e âncoras impede usar simplesmente Theorem 1.1(iv), que para expoente arbitrariamente pequeno oferece tolerância fixa, sem a economia logarítmica necessária ao somar as testemunhas. A próxima investigação pode tentar preservar a densidade de rugosidade nesse transporte, ou obter informação de variância de blocos. Ainda faltam os semiprimos, os setores fora das âncoras e o orçamento de quadrados próprios. Não há E_Q/H<2, prioridade científica estabelecida, revisão independente ou formalização Lean. Legendre e RH permanecem em aberto.

## 6. Testes

Executado efetivamente em V8 o corpo run de rough_mobius_sample_cells_test.js, antes de registrar a mesma representação textual, e repetida a execução no momento da publicação. Saída:

{
  "identities": 192000,
  "tailChecks": 768000,
  "divisorTerms": 915625,
  "samplingCases": 352,
  "samplingCells": 143814,
  "containmentChecks": 641086,
  "multiplicityChecks": 8472,
  "aggregateTailChecks": 2464,
  "taylorChecks": 719070,
  "maxTaylorNormalizedError": 0.005830518190254708
}

A identidade (2) foi verificada para v<=24000 e oito limiares q, inclusive potências; quatro cortes testam a cobertura exata da cauda. Células racionais, separação, contenção, multiplicidade e orçamento agregado foram verificados por produtos inteiros em Number abaixo de 2^53. Os pontos amostrais e o resto de Taylor foram calculados com ponto flutuante e tolerância 3e-12; maxTaylorNormalizedError é o maior erro observado de sqrt(1+z) versus polinômio nos pequenos testes, não o erro assintótico da fase completa. As amostras geométricas usam d e e artificiais, não constituem experimento de distribuição de Möbius em intervalos reais na escala assintótica das âncoras. Não certificam o teorema externo, Mertens, as assíntotas, nem Lean. Sem merge, force, PR upstream, build remoto oneroso solicitado ou despesa externa.
