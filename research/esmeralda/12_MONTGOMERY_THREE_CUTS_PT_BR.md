# Etapa 12 — Três cortes de Montgomery e um critério condicional esparso

10/12/2026. Continuação da Etapa 11, commit 69ecb94ced9e5f3b474352af604f202ca7058164. Derivação matemática em texto. Não é prova de RH, GRH ou Legendre, nem alegação de originalidade. A parte sobre primos assume RH e uma hipótese quantitativa adicional NÃO demonstrada. O objetivo é reduzir a quantidade de informação de correlação exigida para Legendre assintótica.

## 1. Comparação com a literatura

A. Languasco, A. Perelli e A. Zaccagnini, Explicit relations between pair correlation of zeros and primes in short intervals, J. Math. Anal. Appl. 394 (2012), 761–771, https://doi.org/10.1016/j.jmaa.2012.04.058 . Texto completo disponibilizado por um dos autores em https://www.researchgate.net/publication/256759960_Explicit_relations_between_pair_correlation_of_zeros_and_primes_in_short_intervals .

Conferidas (1.3)–(1.7), Teoremas 1 e 3. A versão de F de 2012 usa apenas ordenadas positivas, com termo principal T/(2pi)(log(T/(2pi))-1). Para o regime de erro O(T log^(-beta)T), beta>0, a equação (1.7) fornece, sob as hipóteses e faixas uniformes especificadas, erro no segundo momento MULTIPLICATIVO da ordem

    X² theta (loglog(1/theta))^(1/2) / log^((beta-1)/2)(1/theta).

Para beta>1, esse erro é o(X² theta). O Teorema 3 relaciona momentos multiplicativos e aditivos com outra perda logarítmica. Aplicar literalmente as duas perdas no regime de logaritmos exige beta>5 para produzir erro o(Xh) pela rota aditiva, desde que as faixas de uniformidade necessárias sejam satisfeitas. Isso não é um limite de possibilidade: o próprio momento multiplicativo, se conhecido com precisão e uniformidade suficientes, pode servir ao critério de lacunas, e outras transferências são possíveis.

A. Languasco, A. Perelli e A. Zaccagnini, An extension of the pair-correlation conjecture and applications, Math. Res. Lett. 23 (2016), 201–220, https://doi.org/10.4310/MRL.2016.v23.n1.a10 .
PDF: https://archive.intlpress.com/site/pub/files/_fulltext/journals/mrl/2016/0023/0001/MRL-2016-0023-0001-a010.pdf .
Conferidas pp. 202, 205 e 207. Esse trabalho usa ordenadas com ambos os sinais, a função estendida F(X,T,tau), e hipóteses H(eta) que já levam a resultados pontuais em intervalos curtos. O Teorema 2 com eta<1/2 e epsilon suficientemente pequeno implica, na escala h~sqrt(x), a assíntota de psi(x+h)-psi(x) e consequentemente Legendre assintótica, descontando potências próprias. As hipóteses H(eta) não seguem de RH por si só. A discussão da p.205 explicita que recuperar informação localizada a partir da correlação ordinária custa precisão no termo de erro. Ver também T. H. Chan, More precise pair correlation of zeros and primes in short intervals, https://arxiv.org/abs/math/0206292 .

Nossa derivação a seguir não é uma afirmação de melhora dos melhores teoremas da literatura. Ela especializa o alvo a um único corte de altura e três pontos reais para cada quadrado, usando a mesma ideia de localização por diferenças explorada nas primeiras etapas de Esmeralda. Não foi feita revisão exaustiva de prioridade; técnicas de localização da correlação têm precedentes, inclusive Heath-Brown e Goldston, e Goldston–Montgomery.

## 2. Identidade exata de três cortes

Para um multiconjunto finito de ordenadas reais, com multiplicidades, escreva

    P_T(t)=sum_{|gamma|<=T} exp(i gamma t),
    F_T(t)=sum_{|gamma|,|gamma'|<=T} exp(i (gamma-gamma')t)
                                 *4/(4+(gamma-gamma')²).

Com zeros reais da zeta, a notação inclui ambos os sinais. Para o caso finito, a transformada elementar do peso exponencial implica

    F_T(t)=integral_R exp(-2|v|) |P_T(t+v)|² dv >= 0.

Não se precisa de RH para essa identidade de ordenadas; não se confunde F_T(t) com a notação F(X,T) da literatura: X=exp(t). A normalização é a da versão assinada de LPZ 2016.

Para s>0 defina D_s F_T(t)=2 cosh(2s) F_T(t)-F_T(t-s)-F_T(t+s). A combinação dos pesos é

    2 cosh(2s) exp(-2|v|)-exp(-2|v-s|)-exp(-2|v+s|)
      = 2 sinh(2(s-|v|)) 1_{|v|<=s}.

Prova: por simetria tome v>=0; se v>=s, as duas exponenciais deslocadas somam 2cosh(2s)e^(-2v); se 0<=v<=s, a diferença é e^(2s-2v)-e^(-2s+2v). Portanto

    D_s F_T(t)=2 integral_{-s}^s sinh(2(s-|v|)) |P_T(t+v)|² dv >= 0.

Em particular, para 0<L<s,

    integral_{-L}^L |P_T(t+v)|² dv <= D_s F_T(t)/(2 sinh(2(s-L))).

Esta desigualdade não pressupõe sinais das contribuições individuais. A combinação tem suporte compacto e é não negativa.

## 3. Teorema condicional em três pontos

**Proposição.** Assuma RH. Fixe beta>1, p=(beta-1)/4 e, para cada inteiro n suficientemente grande, defina

    c=n(n+1), t_n=log c, L=log(1+1/n),
    T=T_n=n(log n)^p, s=s_n=(log T)^(-(beta+1)/2),
    M(T)=T/pi [log(T/(2pi))-1].

Se existir uma constante C independente de n e de j=-1,0,1 tal que

    |F_{T_n}(t_n+j s_n)-M(T_n)| <= C T_n (log T_n)^(-beta)

para todos os n suficientemente grandes e os três valores de j, então

    sum_{n²<l<(n+1)²} Lambda(l) K_n(l) = n(1+O_beta,C((log n)^(-p/2))),

para o kernel fixo em coordenadas normalizadas definido abaixo. Em particular existe um primo estritamente entre n² e (n+1)² para todo n suficientemente grande. A estimativa de erro pode incluir as constantes absolutas da contagem de zeros e as do kernel, escolhido somente em função de beta. O limiar não foi tornado efetivo.

### 3.1 Controle de energia local

Temos L~1/n, s/L->infinito e s->0. Escreva E=T log^(-beta)T e use M(T)=O(T log T). Pelas três hipóteses,

    D_s F_T(t_n)
        = (2cosh(2s)-2) M(T) + O_C(E)
        = O_C(s² T log T + E).

Como s>=2L eventualmente, 2sinh(2(s-L))>=2s. Assim

    integral_{-L}^L |P_T(t_n+v)|² dv
        <<_C s T log T + E/s
        <<_C T log^((1-beta)/2)T.

O s escolhido equilibra exatamente os dois erros. Não se precisam de estimativas de F em todo o intervalo entre os três pontos.

### 3.2 Kernel suave por partes e cauda

Escolha k=2+ceil(1/p). Defina g(v)=c_k(1-v²)^k em [-1,1], zero fora, com c_k>0 escolhido para integral_R g=1. Este kernel é fixo quando beta é fixo, par, não negativo, de suporte estrito no interior. A sua transformada na convenção angular

    ghat(u)=integral_R g(v) exp(i u v) dv

satisfaz |ghat(u)|<=min(1,C_k |u|^(-k)) para u!=0: integrar por partes k vezes em [-1,1], pois as derivadas até ordem k-1 se anulam nos extremos. Não se exige g infinitamente diferenciável.

Defina K_n(y)=n y^(-1/2) g(log(y/c)/L) em y>0. Ele se anula fora de (n²,(n+1)²) e 0<=K_n<=||g||_infty. A transformada de Mellin é

    M_K(z)=n c^(z-1/2) L integral_{-1}^1 g(v) exp((z-1/2)L v) dv.

Sob RH, a fórmula explícita suavizada (ver Etapa 03) fornece

    S_n=sum_l Lambda(l)K_n(l)=M_K(1)-nL Z_n-V_n,
    Z_n=sum_gamma ghat(gamma L) exp(i gamma t_n),
    V_n=sum_{j>=1} M_K(-2j).

A soma abrange TODOS os zeros não triviais com multiplicidades. A regularidade do peso, o decaimento de sua transformada na faixa crítica e N(T)=O(T log(2T)) asseguram convergência absoluta; alternativamente, aproximar o peso por convolução suave em log e aplicar convergência dominada como na Etapa 03. Como g tem integral 1 e L~1/n, M_K(1)=n(1+O(1/n)); o erro é suficiente (pode-se melhorar usando paridade). O termo trivial satisfaz V_n=O_k(n^-5), pela integral de K_n(y)/(y(y²-1)).

Separe Z_n^T com |gamma|<=T. Por Fubini na soma finita e Cauchy–Schwarz,

    Z_n^T=(1/L) integral_{-L}^L g(v/L) P_T(t_n+v) dv,
    |Z_n^T|² <= (||g||²_2/L) integral_{-L}^L |P_T(t_n+v)|² dv
                <<_{k,C} n T log^((1-beta)/2)T
                <<_{k,C} n² (log n)^(-p).

Logo Z_n^T=O_{k,C}(n (log n)^(-p/2)). Pela contagem clássica de zeros e soma diádica,

    |Z_n-Z_n^T| <<_k L^(-k) T^(1-k) log(2T)
                 <<_k n (log n)^(1-p(k-1))
                 <= O_k(n (log n)^(-p)).

A escolha de k assegura p(k-1)>=1+p. Conclui-se Z_n=o(n), com ganho explícito de ordem log^(-p/2). Como nL~1, S_n=n(1+O_{beta,C}((log n)^(-p/2))).

Não há quadrado de inteiro estritamente dentro dos quadrados consecutivos, e para cada expoente e>=3 existe no máximo uma base inteira cujo e-ésimo poder fica no intervalo (concavidade de t^(2/e)). A contribuição total das potências próprias é O_k(log n loglog n), como na Etapa 03. Portanto S_n~n força primo genuíno. Fim da prova condicional.

A mesma argumentação oferece uma condição mais diretamente unilateral: D_s F_T(t_n)=o(n s) para algum s>=2L com a mesma escolha de T e k já é suficiente. Esta última condição não precisa de uma expansão individual de cada F; é o alvo de curvatura positivo que se pode estudar diretamente. Nenhuma das duas condições foi provada aqui para os zeros da zeta.

### 3.3 Compatibilidade com a versão positiva de 2012

Se F_+(X,T) usa apenas 0<gamma,gamma'<=T, a versão de ambos os sinais vale 2F_+(exp(t),T)+O(log³(2T)). Para a parte cruzada, use |cos|<=1 e agrupe gamma,gamma'>0 em intervalos unitários; há O(log(2+r)) ordenadas por unidade na altura r. A soma de 1/(1+(gamma+gamma')²) sobre esses pares é O(sum_{1<=r<=2T+2} log²(2+r)/(1+r))=O(log³(2T)). Logo um erro hipotético O(T log^(-beta)T) com beta fixo na versão positiva implica a hipótese de nossa proposição, nos três pontos específicos, depois de duplicar o termo principal. Esse argumento usa apenas a contagem clássica para a parte cruzada e não demonstra a hipótese quantitativa.

## 4. O que mudou e o que ainda falta

A Etapa 11 precisava de precisão do segundo termo de Selberg em cortes aditivos próximos. A proposição da seção 3 evita a passagem para o momento aditivo; precisa de um único T_n e três avaliações de F ordinária para cada n, em X=c exp(-s), c, c exp(s). A margem logarítmica beta>1 é suficiente para este esquema ao escolher a suavidade k de acordo com beta. A conjectura usual de correlação de pares com erro relativo o(1) no termo dominante não garante esse controle. RH não o garante pelas estimativas que temos. A forma de segundo termo precisa de uma hipótese nova ou de uma estimativa aritmética independente.

Não se reivindica que seja uma nova condição mínima, nem que supere teoremas existentes com hipóteses uniformes mais amplas. Não se conclui Legendre para todo n sem limiar efetivo e verificação finita. A identidade de três cortes é elementar, e a aplicação particular a Esmeralda precisa de revisão bibliográfica adicional.

Próxima etapa com critério de sucesso: investigar uma cota NÃO tautológica para D_s F_T(t_n) a partir das propriedades aritméticas de zeta, em vez de introduzir outra conjectura equivalente ou suficiente. Se a estimativa disponível tiver perda O(n s log n) ou pior, documentar precisamente a perda. Um possível ponto de entrada é a fórmula de Montgomery para o quadrado da soma de Dirichlet truncada e a análise de termos não diagonais: consultar os trabalhos de LPZ 2016 e 2017 sobre a correlação estendida e conferir se a diferença de três cortes pode ser propagada até esses termos. Não presumir que a cota desejada seja consequência da demonstração de RH de Alpöge.

## 5. Testes efetivamente executados

Com Python, NumPy, SciPy e mpmath, em 10/12/2026:

    python research/esmeralda/pair_localization_test.py --test
    python research/esmeralda/pair_localization_test.py --zeros 24

5/5 testes passaram (0.019 s): identidade e suporte do núcleo, transformada lorentziana, identidade integral e cota de energia, normalização de kernels polinomiais e Cauchy–Schwarz, expoentes logarítmicos.

Calculadas numericamente 24 ordenadas positivas com mpmath.zetazero e incluídos seus conjugados; última altura aproximadamente 87.425274613. O relatório usa s=4L e esse corte finito fixo, para testar a IDENTIDADE, não os parâmetros assintóticos da proposição. A energia local é integral em [-L,L]. A comparação em ponto flutuante não certifica a cauda dos zeros.

| n | D_s F | integral do núcleo | discrepância absoluta | energia local | limite superior |
|---:|---:|---:|---:|---:|---:|
|16|12.517016465|12.517016465|3.38e-14|4.011138847|16.831984823|
|32|3.126009924|3.126009924|2.22e-15|2.334431942|8.417703220|
|64|0.119761537|0.119761537|3.26e-14|0.139488465|0.642777898|
|128|0.294077178|0.294077178|4.22e-15|1.638536182|3.147916568|

Hash Git do código executado no ambiente local: f33065ec518579a772e34f96b8068fb4970d30a7.

Main preservada. Nenhuma alteração na prova formal upstream, nenhum PR, merge, build remoto ou gasto. A proposição é uma demonstração condicional em texto, ainda não formalizada em Lean, e sua originalidade não foi estabelecida. Não houve nova prova da hipótese quantitativa de correlação.
