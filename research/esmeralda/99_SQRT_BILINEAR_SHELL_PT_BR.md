# Etapa 99 — Cancelamento assinado com kernel original em blocos de janelas por fase bilinear de raiz

12/12/2026. HEAD inicial confirmado d5f339fd5c3b1900a1a06f5f1c902f1f45d85941 (98), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Lidas 35,97,98 e consultada 40. A etapa 98 demonstrou cancelamento assinado apenas para peso constante na casca ampla e deu cota inferior para a paridade com kernel original por rearranjo. Aqui recuperamos a média EXATA da paridade com o kernel e transferimos o cancelamento assinado para blocos de bases de comprimento N/log^B N, para qualquer B fixo. Não se afirma cancelamento pontual. Dedução incondicional quanto a RH, independente dos lemas 65/77, usando os resultados de contagem positiva e remoção de defeitos quadráticos de 97, e a estimativa de prefixos de 98. Sujeita a revisão independente.

## 1. Enunciado

Conserve as âncoras fixas da etapa 98 no bloco N<=n<2N: L=log log N, P0=log²(2N), Z=N^(1/L²), primos P0<p<q<=Z, d=pq, a=log p, b=log q. Testemunhas ordenadas (U,V) satisfazem P^-(UV)>q, t=dUV livre de quadrados na janela aberta. Escreva tau(x)=max(0,min(2a,a+b-|x|)), H_n=2n+1, v=(t-n²)/H_n, w(v)=30v²(1-v)². B_w(n;N) e B_w^+(n;N) são as massas triangulares de ambas as paridades e somente paridade par. Defina

    C_w(n;N)=sum lambda(U)lambda(V) w(v) tau(log(U/V)),
    S_w(n;N)=sum lambda(V) w(v) tau(log(U/V)),

nas mesmas testemunhas. As identidades exatas, por lambda(pq)=1 e simetria U,V, são

    B_w^+=(B_w+C_w)/2,
    S_w=sum_{lambda(t)=1} lambda(U) w(v) tau(log(U/V)).

A segunda soma é a contribuição REAL assinada de E_Q restrita a inteiros livres de quadrados com estas âncoras, por agrupamento trapezoidal da etapa 96. O filtro primorial Q_*(n) das etapas 82/83 não altera a soma para N grande, como em 98; não se pretende uniformidade em Q arbitrário.

Para qualquer B>=0 fixo, qualquer intervalo I de bases inteiras consecutivas dentro de [N,2N), comprimento M>=N/(log N)^B, e H_I=sum_{n in I} H_n, demonstramos uniformemente em I

    sum_{n in I} C_w(n;N)=o_B(H_I),
    sum_{n in I} S_w(n;N)=o_B(H_I),                           (1)
    sum_{n in I} B_w^+(n;N) ~ exp(-2 gamma) H_I L.             (2)

A constante de (2) melhora a cota inferior da etapa 98; na casca completa a média ponderada par é exatamente metade da triangular total assintoticamente. Não se afirma que metade de cada janela seja par ou que os valores individuais S_w sejam pequenos.

## 2. O kernel entre quadrados como função periódica

Para t na janela de base n, ponha u=sqrt(t)-n em [0,1]. Então

    v-u=(u²-u)/(2n+1), |v-u|<=1/(4H_n).

Como |w'|<=15, w(v)=w(u)+O(1/N). A extensão periódica de w tem série de Fourier absolutamente convergente

    w(u)=1+sum_{h!=0} c_h e(hu), c_h=-720/(2 pi h)^4,

onde e(x)=exp(2 pi i x). Integre por partes quatro vezes: w,w' e w'' têm valores coincidentes em 0 e 1, a diferença w'''(1)-w'''(0)=720, e w'''' é constante. O coeficiente zero é 1. A série converge uniformemente e coincide com w por unicidade da série de Fourier contínua. Assim para todo inteiro t, e(h u)=e(h sqrt(t)). Os quadrados internos na casca têm w(0)=0, mas podem ser omitidos em todos os modos mediante erro O(N^(1+epsilon)), para qualquer epsilon>0: p,q são determinados por t e a multiplicidade de pares de fatores é <=tau_div(t), peso <=2 log Z. A mesma cota vale em subcascas. Na substituição de w(v) por w(u), o erro é O(1/N) vezes a massa triangular não ponderada, que pela contagem de 97/98 é O(H_I L). Portanto o erro é o(H_I). Nenhuma distribuição de Liouville dentro de uma única janela foi suposta.

## 3. Lema bilinear de fase sqrt(dUV), com intervalos dependentes do segundo índice

Trabalhe temporariamente sem liberdade de quadrados, incluindo os quadrados internos. Escreva I=[n0,n1) nas bases. Fixe p,q e uma camada 0<=s<2a. A condição tau(log(U/V))>s equivale a

    exp(s)/(pq) < U/V < pq exp(-s).

Junte n0²<dUV<n1². Para cada V, os U admissíveis formam um intervalo, interseção da banda de razão e da banda do produto. Além disso U,V em [N/d,2N], pois no suporte de tau ambos estão entre sqrt(t)/d e sqrt(t). Divida os dois índices em blocos diádicos U~P,V~R; nos blocos não vazios dPR~N², P,R<=2N, ambos >=N/(2d). Imponha qualquer coeficiente alpha(U), beta(V) com módulos <=1, incluindo o indicador de rugosidade e, opcionalmente, o sinal lambda em qualquer ou ambos índices. Escreva T_h para a soma de alpha(U) beta(V) e(h sqrt(dUV)) nessa região diádica. Para h inteiro não nulo, Cauchy-Schwarz no primeiro índice seguido da expansão da energia dá

    |T_h|² <= O(P) sum_{V,V'~R} |sum_{U in J(V) intersect J(V')}
                     e(h sqrt(d) (sqrt(V)-sqrt(V')) sqrt(U))|.

O cruzamento de dois intervalos J é um intervalo (ou vazio). A diagonal contribui O(P R) dentro da soma, inclusive quando algum extremo é inteiro. Para V!=V' escreva k=|V-V'|, 1<=k<=O(R). A segunda derivada da fase tem módulo comparável uniformemente a

    |h| sqrt(d) k/(sqrt(R) P^(3/2)) ~ |h| N k/(R P²).

Pela estimativa de segunda derivada de van der Corput, válida também em cada subintervalo, a soma interna é

    << sqrt(|h| N k/R) + P sqrt(R/(|h| N k)).

Há O(R) pares para cada k. Somando k^(1/2) e k^(-1/2) obtemos

    |T_h|² << P [P R + R² sqrt(|h| N) + P R²/sqrt(|h| N)]
           << N^(7/2) |h|^(1/2).

Na última desigualdade usamos P,R<=2N e |h|>=1. Logo |T_h|<<N^(7/4)|h|^(1/4). Esta cota vale mesmo para coeficientes arbitrários limitados e para qualquer comprimento do subintervalo de bases; a geometria não exige que a casca seja larga para os modos não nulos. Não invocamos uma estimativa de primos em intervalos curtos.

Há O(log² N) blocos diádicos. Integre as camadas em s, até 2log p, e some as âncoras (<=Z²). Isso dá, para cada modo não nulo, a cota total

    << Z² log³(2N) N^(7/4) |h|^(1/4).

Como sum |c_h||h|^(1/4)<infinito e Z=N^o(1), a contribuição de todos os modos não nulos juntos é O(N^(7/4+o(1))) no modelo relaxado, uniformemente em I. Não há corte em h nem troca não justificada de somas: em cada N o conjunto de testemunhas é finito e a série absolutamente convergente. Este é o novo ganho analítico; vale para os dois contrastes C_w e S_w com os indicadores de rugosidade absorvidos nos coeficientes, não requer expandi-los em inclusão-exclusão nos modos oscilatórios.

## 4. Modo zero, defeitos de quadrados e escala admissível

Para o modo zero use a estimativa (4) da etapa 98: para cada A fixo e q<=Z, x em [N/(2Z²),4N],

    sum_{v<=x,P^-(v)>q} lambda(v) <<_A x/log^A N.

A prova é a convolução lambda=mu*1_square, TNP com erro clássico para mu, e truncamento de Bonferroni com k~C_A log log N; q^k=N^o(1) e o erro dos momentos é O_A(x/log^(A+2) N). Essa mesma cota aplica-se às diferenças de prefixos com extremos da banda e de qualquer subcasca dentro de [N²,4N²]. Para U fixo, o extremo superior do intervalo de V é <=4N²/(dU). Some U em [N/d,2N], mantendo ou não lambda(U), e integre s. O erro agregado no modo zero, como na etapa 98, é

    <<_A N² log^(2-A)(2N) L².

O fato de os extremos da casca agora serem n0² e n1² não altera nenhum limite da estimativa; ambos continuam entre N² e 4N². Para M>=N/log^B N, H_I>=2NM, tomar A>B+4 fornece o_B(H_I); N^(7/4+o(1)) também é o_B(H_I). Não se deduz o(H_I) para M=N^theta fixo theta<1 a partir desta estimativa de prefixos: o modo zero seria o obstáculo, apesar da economia algébrica nos modos oscilatórios.

Resta restaurar a liberdade de quadrados. A etapa 97 seção 4, com as âncoras fixadas como em 98, dá para cada janela (kernel 1 ou w) defeito o(H_n), uniformemente em N<=n<2N: os primos quadráticos q<r<=n^kappa contribuem O(H_n L sup_{q>P0} log² q/q)+n^(3/4+kappa+o(1)); os maiores contribuem o(H_n) por contagem de divisores quadrados e a cota elementar de divisores, kappa=1/100. A primeira expressão é o(H_n) pois P0=log²(2N). Multiplicar o defeito por um sinal de módulo <=1 não o aumenta; somar as janelas custa o(H_I). Os quadrados internos e a diferença entre w(v) e w(u) já foram tratados. Assim (1) segue para os filtros originais. Finalmente a etapa 97/98 dá B_w(n;N)=(2 exp(-2 gamma)+o(1)) H_n L uniformemente, e o projetor exato de paridade demonstra (2).

Para a casca inteira I=[N,2N), a fração ponderada por H_n de bases com B_w^+/(H_n L)>=C/4, C=2 exp(-2 gamma), tem liminf >=1/3: a média tende a C/2 e o máximo é <=C+o(1). Como H_n<=4N e H_I=3N², a fração não ponderada tem liminf >=1/4. Por exemplo, pelo menos 24% das bases para N suficientemente grande satisfazem B_w^+/H_n >= (C/4) L. Isso melhora quantitativamente o diagnóstico da etapa 98 (5% com limiar menor), mas continua uma afirmação da massa TRIANGULAR, não de E_Q. A soma assinada com kernel na mesma casca é o(N²).

## 5. Fontes e testes

Consultadas e conferidas visualmente nesta rodada: Graham e Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2, p.8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf ; Green e Tao, The Möbius function is strongly orthogonal to nilsequences, Annals 175 (2012) 541–566, preprint pp.1–2, https://arxiv.org/pdf/0807.1736 (apenas a estimativa clássica de Möbius em prefixos, não o teorema de nilsequências). O lema bilinear e a localização em blocos de janelas são deduções desta rodada, não atribuídas aos autores. O resultado de contagem bilateral e a remoção de defeitos quadráticos são reutilizados da etapa 97.

O corpo run de sqrt_bilinear_shell_test.js foi executado efetivamente em V8 nesta rodada. Saída:

{
  "integers": 679082,
  "witnesses": 76026,
  "projectors": 76026,
  "layers": 2505948,
  "kernels": 76026,
  "aggregates": 36,
  "intervals": 74023,
  "correlations": 92552,
  "energies": 100,
  "fourier": 1001,
  "maxFourierError": 3.033905718337017e-7,
  "maxPhaseError": 6.576739153274502e-12
}

Os testes usam fatoração inteira e âncoras artificiais p,q<=19; os cortes de camada log k são comparados por BigInt inclusive na banda sqrt(t), não por arredondamento de logs. Os projetores, troca de U,V e agregação sem peso são exatos. O kernel, expansão da energia complexa, diferença de fase e série de Fourier são comparados em ponto flutuante com tolerâncias explícitas. As bandas e interseções são testadas com coeficientes arbitrários limitados. Não são testes da assíntota nem dos parâmetros P0,Z no regime N grande, e não houve execução separada em Node ou Lean.

## 6. Decisão e limites

Decisão: tratar a oscilação do kernel pela fase de raiz antes de buscar cancelamento em uma única janela. A etapa 98 só provava cancelamento sem peso; agora se conserva o kernel original em blocos menores que a casca inteira, e obtém-se a média exata da paridade triangular. A parte oscilatória admite economia de potência mas o modo zero ainda depende de prefixos longos. O cancelamento assinado não é absoluto, e não se controla a distribuição de S_w entre as bases nem a contribuição fora das âncoras P0<p<q<=Z. Não houve melhoria do orçamento dos quadrados próprios R_Q (distinto dos defeitos quadráticos na contagem de testemunhas), semiprimos, limiar E_Q/H<2, verificação independente, prioridade científica ou certificação Lean. Legendre e RH permanecem em aberto. Sem merge, force, PR upstream, build remoto oneroso ou despesa externa.
