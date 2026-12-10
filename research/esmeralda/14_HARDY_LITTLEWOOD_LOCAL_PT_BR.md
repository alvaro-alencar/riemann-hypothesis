# Etapa 14 — Série singular, resíduos locais e estabilidade de correlações globais

10/12/2026. Continuação da Etapa 13, commit c9c21dcc73bc8f461abc1d5d1abdc3d11a2b4191. Demonstrações em texto. Nenhuma prova de RH ou Legendre, nova certificação Lean ou reivindicação de originalidade. Não obtivemos uma nova estimativa das correlações dos primos reais. Para calibrar precisamente o erro, retornamos nesta etapa ao momento aditivo local da Etapa 11, na versão von Mangoldt. Não afirmamos ter majorado a soma oscilatória da Etapa 13.

## 1. Referência e cancelamento do modelo

H. L. Montgomery e K. Soundararajan, Primes in short intervals (2004), https://arxiv.org/abs/math/0409258 , https://doi.org/10.1007/s00220-004-1222-4. Conferidos no PDF original a introdução, equações (1), (3)–(8) e (16), páginas 1–4 do preprint. Eles trabalham com Lambda_0(k)=Lambda(k)-1 e séries singulares centradas. Para pares de diferença d>0, escreva S(d)=S({0,d}); S_0({0,d})=S(d)-1. A fórmula incondicional (16) para R_2(h) é

    R_2(h)=2 sum_{1<=d<h} (h-d)(S(d)-1)
          = -h log h + (2-gamma-log(2pi))h + O_epsilon(h^(1/2+epsilon)).

Não confundir esse teorema sobre a série singular com a conjectura de que as correlações reais de Lambda seguem a série singular.

Para d ímpar, S(d)=0. Para d par,

    S(d)=2 C2 prod_{p|d,p>2}(p-1)/(p-2),
    C2=prod_{p>2}(1-1/(p-1)^2).

A expansão em divisores é S(d)=2 C2 sum_{r|d,r odd} a(r), com a(r)=prod_{p|r}1/(p-2) para r ímpar livre de quadrados, zero nos demais casos. Essa identidade elementar também foi testada exatamente. A avaliação numérica da série na seção 5 é diagnóstico, não certificado do produto infinito.

## 2. Identidade aritmética localizada

Para inteiros n>=2, fixe a=n², b=(n+1)², Y=n, h=n+1. Ponha mu(k)=Lambda(k)-1. O momento LOCAL de psi (distinto de theta na Etapa 11) é exatamente

    E_n = sum_{a<=t<a+Y, t integer} [sum_{t<k<=t+h} mu(k)]².

A soma coincide com a integral correspondente em [a,a+Y], pois h e os cortes são inteiros. Seja

    L(p,q)=max(0,min(a+Y,p,q)-max(a,p-h,q-h)).

É o número de inteiros t em [a,a+Y) que contêm p e q em (t,t+h]. A igualdade vem de contar os pontos inteiros de uma interseção de intervalos semiabertos com extremos inteiros. Logo

    E_n=D_n+2 sum_{d=1}^{h-1} sum_k W_d(k) mu(k)mu(k+d),
    D_n=sum_k L(k,k) mu(k)^2,
    W_d(k)=L(k,k+d).

O peso W_d é não negativo, de suporte finito em a<k<a+Y+h-d, unimodal (forma trapezoidal, interseção de um intervalo fixo de comprimento Y com outro de comprimento h-d), de máximo <=min(Y,h-d) e variação total <=2min(Y,h-d). Por contar primeiro t, cada t tem h-d pares (k,k+d), logo

    sum_k W_d(k)=Y(h-d).

O diagonal satisfaz 0<=D_n=O(n² log² n) SEM RH, usando |mu(k)|<=1+log b, O(n) valores de k e L<=n. Isso já é o(n³).

Defina o resíduo real r_d(k)=mu(k)mu(k+d)-(S(d)-1) e

    M_{n,d}=max_{a<=z<=b, z integer} |sum_{a<k<=z} r_d(k)|.

Definir a soma para k+d>b não é problema: Lambda existe para todos os inteiros; esses termos não têm peso. Por soma parcial discreta e suporte de W_d,

    |sum_k W_d(k) r_d(k)| <= 2 min(Y,h-d) M_{n,d}.

A substituição do termo principal da série singular na identidade de energia é EXATA:

    E_n=D_n+Y R_2(h)+2 sum_{d=1}^{h-1} sum_k W_d(k) r_d(k).

A contribuição Y R_2(h) é -n h log h+O(nh), portanto o(n³), pelo resultado clássico. Consequentemente, para

    B_n^corr = sum_{d=1}^n (n+1-d) M_{n,d},

temos a cota incondicional

    E_n <= O(n² log² n)+4 B_n^corr.

O erro de correlação ainda não foi estimado de forma suficiente. Esta desigualdade explicita o orçamento de resíduos locais; não é uma cota nova desses resíduos. O fator 4 vem de pares ordenados e variação total, não de uma constante conjecturada.

## 3. Implicação para lacunas entre quadrados

Se (a,b) não contiver primo, as janelas inteiras (t,t+h] usadas acima também não contêm primos (o máximo extremo é b-1). No intervalo aberto entre quadrados não há quadrados inteiros, e para cada e>=3 há no máximo uma base inteira com e-ésima potência no intervalo: a diferença (n+1)^(2/e)-n^(2/e)<1. Logo a massa de potências próprias de primos é <= log b sum_{3<=e<=floor(log_2(b-1))} 1/e = O(log n loglog n), como nas etapas anteriores. Assim, uniformemente em t,

    sum_{t<k<=t+h} Lambda(k)=O(log n loglog n).

Uma lacuna força E_n >= n(h-O(log n loglog n))²=(1-o(1))n³. A comparação da seção 2 mostra que

    limsup_{n->infty} B_n^corr/n³ < 1/4

seria SUFICIENTE para Legendre assintótica. Em particular, M_{n,d}<=c n uniformemente em d<=n, para c<1/2 fixo e todo n grande, serviria, pois sum_{d=1}^n (n+1-d)=n(n+1)/2. Esta condição admite informação ponderada em d e não exige que cada resíduo seja o(n) separadamente. Nenhuma das estimativas de M_{n,d} ou B_n^corr foi demonstrada. A conclusão para todos n ainda requer resolver a faixa finita. Não se reivindica que esta seja uma condição mínima ou inédita.

Na versão global quantitativa de Hardy-Littlewood com erro O_epsilon(X^(1/2+epsilon)) para cada deslocamento, diferenças de dois prefixos a~n² e z~n² fornecem em geral apenas O_epsilon(n^(1+2epsilon)), mesmo supondo uniformidade nos deslocamentos móveis. O mesmo vale para os resíduos centrados, via os termos de primeira ordem. Substituir essa cota em B_n^corr não permite obter o limiar de 1/4. A próxima seção demonstra uma obstrução lógica a essa extração puramente numérica.

## 4. Lema de estabilidade de todas as correlações globais de ordem fixa

Proposição (modelo abstrato). Seja w(k) uma sequência real não negativa com w(k)<=C log(2k). Defina D como a união dos intervalos inteiros abertos entre n_j² e (n_j+1)², n_j=2^j, j>=2. Ponha w'(k)=0 em D e w'(k)=w(k) fora de D. Para qualquer inteiro r>=1 FIXO, uniformemente para deslocamentos inteiros 0<=d_i<=X, temos

    0 <= sum_{k<=X} prod_{i=1}^r w(k+d_i)
          - sum_{k<=X} prod_{i=1}^r w'(k+d_i)
       = O_{r,C}(sqrt(X) log^r(2X)).

As somas são sobre inteiros positivos; o enunciado inclui deslocamentos repetidos, embora a aplicação à conjectura usual use distintos.

Prova: D tem O(sqrt X) pontos até 2X, pois cada bloco tem 2 n_j pontos, n_j<=sqrt(2X), e os n_j formam progressão geométrica. Para cada i, o conjunto de k<=X com k+d_i em D possui O(sqrt X) pontos, independentemente de d_i. O conjunto em que o produto muda está contido na união desses r conjuntos. Cada diferença de produtos está entre 0 e (C log(4X))^r. A cota segue. Alternativamente, por telescopagem de produtos, o erro é limitado por r (C log(4X))^(r-1) vezes a massa total removida até 2X. Fim.

Para w=Lambda, w' possui infinitas janelas totalmente vazias, inclusive de potências próprias. Se a sequência original satisfizer, HIPOTETICAMENTE, para cada r fixo e epsilon>0,

    sum_{k<=X} prod Lambda(k+d_i)
      = S({d_1,...,d_r}) X + O_{r,epsilon}(X^(1/2+epsilon))

uniformemente para deslocamentos distintos em [0,X], a sequência apagada satisfará as mesmas estimativas, pois log^r(2X)=O_{r,epsilon}(X^epsilon). O lema não supõe essa conjectura como fato. A mesma estabilidade vale para uma versão centrada (expandir produtos em subconjuntos) e para estimativas globais cumulativas do tipo O(sqrt X log² X), pois a diferença cumulativa r=1 é O(sqrt X log X). Não é necessário RH para a demonstração do lema de estabilidade.

**Escopo:** este é um contramodelo condicional à suficiência de uma família de estimativas numéricas globais sobre sequências abstratas; a sequência apagada não é a função de von Mangoldt dos inteiros. Não satisfaz necessariamente o produto de Euler, as identidades multiplicativas ou a fórmula explícita da zeta. Não implica que RH com Hardy-Littlewood e outras propriedades aritméticas reais seja incapaz de demonstrar Legendre. Não estabelece independência lógica das conjecturas. Mostra que extrair Legendre apenas das estimativas globais especificadas, sem utilizar nenhuma estrutura adicional excluída pela construção, não funciona. O resultado estende a ideia da Etapa 11 de estabilidade da energia global a produtos de ordem fixa. A novidade perante a literatura não foi estabelecida.

## 5. Testes e números obtidos

    python research/esmeralda/hl_local_test.py --test
    python research/esmeralda/hl_local_test.py

Execução local efetiva: 5/5 testes aprovados em 0.098 s. Identidade de energia centrada, soma dos pesos de cada diferença, variação dos pesos, limite de remoção para produtos de ordem 1 a 4 com pesos racionais artificiais, expansão em divisores da série singular. Os testes de identidade são em inteiros/racionais exatos; a avaliação da série singular usa ponto flutuante e o produto C2 truncado em primos<=200000. Nenhuma cauda certificada; nenhuma computação de correlações reais de Lambda.

C2 truncado=0.660162066821.

| h | 2 sum(h-d) S(d)/h² | R_2(h)/(h log h) | R_2(h)/h² |
|---:|---:|---:|---:|
|64|0.913124536|-1.096455375|-0.071250464|
|256|0.972897423|-1.070887221|-0.023196327|
|1024|0.991851423|-1.059535886|-0.007172015|
|4096|0.997624722|-1.049457294|-0.002131138|
|16384|0.999321692|-1.042182639|-0.000617273|
|65536|0.999809566|-1.035157749|-0.000175175|

Hash Git local do código executado: 7bf5ee0750210cce09a075e710361c16cfd1be96.

## 6. Decisão de pesquisa

O termo principal da série singular é conhecido e suficientemente pequeno quando centralizado. O limite importante permanece o resíduo LOCAL. Estimativas globais de correlação de ordem fixa com erro quase de raiz quadrada não constituem uma rota suficiente por si só, conforme o modelo de remoção. Não foi obtida uma nova estimativa desse resíduo, nem resolvida a soma assinada da Etapa 13.

Após quatorze etapas, evitar continuar trocando o gargalo por condições suficientes semelhantes. Próxima tentativa deve usar estrutura aritmética não preservada pelas remoções artificiais: por exemplo, a identidade exata Lambda=mu_Mobius * log, com uma decomposição de Vaughan ou Heath-Brown e controle de somas bilineares efetivamente localizadas. Antes de afirmar que essa rota funciona, testar a escala de parâmetros e a perda de erro; não confundir um crivo superior com uma cota inferior de primos. Separadamente, a auditoria formal independente dos cinco teoremas do repositório RH continua um objetivo válido, distinto da conjectura de Legendre.

Sem alteração da prova upstream, PR, merge ou gasto externo iniciado. Main preservada. Formalização Lean e originalidade pendentes.
