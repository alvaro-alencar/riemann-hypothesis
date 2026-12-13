# Etapa 98 — Obstrução de paridade par em proporção positiva das janelas e cancelamento em casca larga

12/12/2026. HEAD inicial confirmado c385ff2ca1c5d0f9baad5286ffaccc6a858119a3 (97), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Lidas 35,83,96,97. A etapa 97 estabeleceu divergência da massa triangular livre de quadrados SEM selecionar paridade. Nesta rodada restauramos a paridade e provamos divergência em uma proporção positiva das janelas, usando cancelamento clássico de Liouville em intervalos longos e uma desigualdade de rearranjo do kernel. Não há inferência de cancelamento pontual a partir de média. Resultado incondicional quanto a RH e independente dos lemas internos 65/77, sujeito a revisão independente.

## 1. Enunciado preciso

Sejam N inteiro grande, L=log log N, P0=(log(2N))², Z=N^(1/L²). Fixe essas âncoras para TODO o bloco N<=n<2N. Para primos P0<p<q<=Z, d=pq, a=log p, b=log q, escreva tau(x)=max(0,min(2a,a+b-|x|)). Testemunhas ordenadas (p,q,U,V) têm P^-(UV)>q, t=dUV livre de quadrados e n²<t<(n+1)². P^-(1)=infinito. Defina v=(t-n²)/H_n, H_n=2n+1, w(v)=30v²(1-v)². Para g>=0, denote B_g(n;N) a soma g(v) tau(log(U/V)) das testemunhas e B_g^+(n;N) a mesma soma com lambda(t)=+1. Ponha C=2 exp(-2 gamma), onde gamma é a constante de Euler.

Demonstramos

    sum_{N<=n<2N} B_1^+(n;N) ~ (C/2) 3N² L,                (1)
    liminf_{N->infty} sum_{N<=n<2N} B_w^+(n;N)/(3N² L)
                    >= (53/256) C.                         (2)

Consequentemente, para N suficientemente grande, pelo menos N/20 bases n no bloco satisfazem

    B_w^+(n;N) >= (53/512) C H_n L.                          (3)

O fator em (2) é aproximadamente 0,1305; o de (3), 0,0653. Essas são cotas inferiores para a soma TRIANGULAR de testemunhas de paridade par, não para a massa absoluta dos coeficientes reais, nem para E_Q. O filtro primorial Q_*(n)<=n^delta das etapas 82/83 não altera estas testemunhas para N grande: seu maior primo é O_delta(log(2N)) por TNP. As âncoras escolhidas são um subconjunto das âncoras variáveis de 97 para cada n no bloco (Z(n) crescente para n grande). Logo mesmo restaurar exclusivamente a paridade par na relaxação triangular de 96 não fornece uma cota O(H_n) uniforme.

## 2. Cota de Liouville com remoção de primos pequenos em prefixos longos

Entrada clássica incondicional: M(x)=sum_{j<=x}mu(j)<<_A x/log^A(2x) para qualquer A>0. Da identidade lambda(j)=sum_{h²|j}mu(j/h²) segue a mesma cota para Llambda(x)=sum_{j<=x}lambda(j): some h<=x^(1/4) usando log(x/h²)>=log x/2 e sum h^-2 finita; para h>x^(1/4) use M(y)<=y, dando O(x^(3/4)). Referência conferida visualmente: Green e Tao, The Möbius function is strongly orthogonal to nilsequences, Annals 175 (2012), 541–566, https://arxiv.org/pdf/0807.1736 , p.2 do preprint, estimativa clássica e (1.1) com alpha=0. Não necessitamos do resultado geral de nilsequências nem de RH.

Para q<=Z e x em [N/(2Z²),4N], provamos, para cada A fixo,

    sum_{v<=x, P^-(v)>q} lambda(v) <<_A x/(log N)^A.          (4)

Seja r(v) o número de divisores primos distintos de v <=q. Escolha k par da ordem de C_A L, com C_A fixo suficientemente grande. Pelo sanduíche de Bonferroni, o indicador r=0 está entre P_k(v)=sum_{j<=k}(-1)^j binom(r(v),j) e P_{k-1}; portanto |1_{r=0}-P_k|<=binom(r(v),k). A soma do erro em módulo (mesmo depois de multiplicar por lambda) é no máximo

    x (sum_{prime l<=q} 1/l)^k/k! <<_A x/(log N)^(A+2).

Aqui Mertens dá sum 1/l<=L+O(1); escolha C_A usando k! >= (k/e)^k. Na parcela truncada, cada e livre de quadrados suportado em primos <=q com omega(e)<=k satisfaz e<=Z^k=N^o(1). A multiplicatividade completa cancela mu(e)lambda(e)=1. Logo a soma truncada é exatamente sum_e Llambda(x/e). Como x/e>=N^(1-o(1)), a estimativa clássica com expoente A+2 majoriza sua soma absoluta por

    <<_A x/(log N)^(A+2) * sum_e 1/e
    <= O_A(x/(log N)^(A+2) * prod_{prime l<=q}(1+1/l))
    <<_A x/(log N)^(A+1).

O último passo usa o produto de Mertens, pois prod(1+1/l)<=prod(1-1/l)^-1<<log(2q). Isto prova (4) uniformemente no intervalo indicado. Nenhuma conclusão sobre prefixos curtos ou intervalos de comprimento O(1).

## 3. Contraste de paridade e soma assinada em uma casca larga

Trabalhe primeiro SEM liberdade de quadrados, em N²<t<4N², incluindo eventuais quadrados internos. Nas camadas 0<=s<2a, tau>s equivale a sqrt(t) exp(s/2)/d<U<sqrt(t) exp(-s/2); por simetria vale também para V. Assim U,V pertencem a [N/d,2N]. Para U fixo, as condições t na casca e tau>s cortam V por um único intervalo, interseção de [N²/(dU),4N²/(dU)] com (U exp(-a-b+s),U exp(a+b-s)) e [N/d,2N]. Os extremos, quando o intervalo é não vazio, estão no domínio (4); o superior não excede 4N²/(dU). Extremos abertos/fechados custam O(1), absorvido pela mesma cota porque N/d=N^(1-o(1)).

Aplicando (4) a diferença de prefixos e mantendo P^-(U)>q, obtemos para cada s uma cota em módulo

    <<_A N²/(d (log N)^A) * sum_{N/d<=U<=2N} 1/U
    <<_A N² log(2d)/(d (log N)^A)

tanto para o contraste lambda(U)lambda(V) quanto para lambda(V) sozinho. A presença do fator lambda(U), de módulo 1, não altera o argumento. Integre s até 2 log p e some p,q. Como log p, log(2d)<<log N e sum_{p<=Z}1/p=O(L), cada contraste agregado é O_A(N² (log N)^(2-A) L²)=o(N²), tomando A>3. A integração por camadas é legítima por finitude. Não há uso de cancelamento em intervalos de V correspondentes a uma única janela de n (que podem ter comprimento O(1)).

Resta restaurar mu²(t)=1. A etapa 97, seção 4, majoriza o defeito de quadrados por O(H_n L sup_{q>P0} log² q/q)+n^(3/4+1/100+o(1))+o(H_n), uniformemente em n do bloco, com a última parcela proveniente de quadrados grandes. A mesma demonstração vale para o kernel 1 na janela aberta; ela só usa o comprimento da janela, a camada de tau, e a estimativa uniforme de pares. Como P0=(log(2N))², L sup log² q/q=o(1), logo o defeito é o(H_n). Para os quadrados t=j² internos da casca, há O(N) inteiros; cada um tem no máximo tau_div(t) testemunhas (p,q determinados unicamente pelas condições de rugosidade) e peso O(log N), portanto O_epsilon(N^(1+epsilon))=o(N²), pela cota elementar de divisores. Assim as duas somas assinadas permanecem o(N²) após a restauração de mu²(t)=1 e divisão em janelas abertas.

Como lambda(pq)=1, o projetor da paridade par é (1+lambda(U)lambda(V))/2. Logo a massa triangular par não ponderada na casca é metade da massa total mais o(N²). Além disso a identidade exata, SOMENTE no conjunto livre de quadrados, por troca U,V, é

    sum_{lambda(t)=1} lambda(U) tau(log(U/V))
       = sum_{t de ambas paridades} lambda(V) tau(log(U/V)),

com os mesmos filtros, agrupamento por t e qualquer peso dependente só de t. Isso decorre de lambda(U)(1+lambda(U)lambda(V))/2=(lambda(U)+lambda(V))/2. Portanto a contribuição assinada real de E_Q restrita a estas âncoras também é o(N²) na casca com peso 1. O termo A(t) é a identidade trapezoidal de 96; para t par livre de quadrados não há sinal extra de p,q. Não estendemos esta cota assinada ao kernel quartico nem à janela individual. A soma assinada pequena em média pode coexistir com grandes contribuições positivas e negativas individuais.

## 4. Transferência da obstrução ao kernel original sem hipótese sobre a distribuição da paridade dentro das janelas

A prova da etapa 97, (2)–(4), dá uniformemente para N<=n<2N, para qualquer subintervalo J da janela de comprimento h,

    soma de tau sobre testemunhas sf em J
        = (h/H_n) (C+o(1)) H_n L + o(H_n L).

Justificativa da uniformidade: as âncoras são fixas no bloco, ainda P0->infinito, Z=N^o(1), q^k=N^o(1) com k da ordem de L; n~N. Na contagem bilateral de 97, o erro de discrepância é O(N^(3/4) log N) por par de condições de divisibilidade. As bandas internas e externas diferem em O(1/N) na largura logarítmica; a integração em s preserva a largura principal 2ab. O erro agregado de Bonferroni e discrepância é uniforme em J; o defeito sf é o(H_n) pela seção anterior. A soma principal de 97 é C L(1+o(1)) para estas âncoras, pois log log Z-log log P0=L-O(log L). Não se exige que a assíntota seja relativa quando h é pequeno.

Logo, integrando superníveis (um número limitado de intervalos) para g=1,w e f=(c-w)_+, obtemos

    B_g(n;N)/(H_n L) = C integral_0^1 g(v)dv + o(1),

uniformemente em n. Aqui f tem superníveis que são união de no máximo dois intervalos. O resultado para g=1 e a seção 3 demonstram (1), usando sum H_n=3N².

Escolha c=w(1/4)=135/128. Ponto a ponto, para o projetor de paridade I em {0,1},

    w I >= c I - (c-w)_+.

Multiplique pela massa de testemunha tau>=0 e some todas as janelas. A seção 3 e a uniformidade anterior dão

    liminf sum B_w^+/(3N² L)
       >= C [c/2 - integral_0^1 (c-w)_+ dv]
       = C integral_{[0,1/4] union [3/4,1]} w(v)dv
       = C * 53/256.

A identidade intermediária usa w simétrico, crescente até 1/2, menor que c exatamente nos dois quartos externos. A integral é 2[10v³-15v⁴+6v⁵] em v=1/4. Trata-se da menor integral ponderada permitida se soubermos APENAS que a massa positiva total é uniformemente distribuída e metade dela é par: a metade par pode concentrar-se nas bordas de menor peso. Não se afirma que essa configuração extremal seja aritmeticamente realizável.

Finalmente, seja F_N a fração ponderada por H_n de bases com B_w^+/(H_n L)>=(53/512)C. Temos B_w^+<=B_w=(C+o(1))H_n L, enquanto a média ponderada tem liminf >=(53/256)C. Assim liminf F_N>= (53/512)/(1-53/512)=53/459. Como H_n<=4N e sum H_n=3N², a fração de bases é no mínimo (3/4)(53/459)-o(1)>1/20. Isso prova (3). Não se demonstrou divergência em TODAS as bases, mas basta esta proporção positiva para refutar a esperança de O(H_n) uniforme para a soma triangular que conserva somente a paridade.

## 5. Referências, testes, limites

Referência nova consultada e conferida visualmente: B. Green, T. Tao, Annals of Mathematics 175 (2012), 541–566, DOI 10.4007/annals.2012.175.2.3, https://arxiv.org/pdf/0807.1736 p.2, para a cota clássica de Möbius (não para a nova dedução). Conferido também o Teorema III de Erdős–Turán, On a problem in the theory of uniform distribution I (1948), p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf , empregado na etapa 97. Mertens e a discrepância bilateral são reutilizados de 97; não alegamos reconferência integral do original de Mertens nesta rodada. Nenhuma atribuição das deduções novas aos autores citados.

Executado efetivamente o corpo run de even_triangular_shell_test.js em V8 antes de publicar a mesma representação textual. Saída:
{
  "conv": 129600,
  "bonf": 128000,
  "prefix": 864,
  "integers": 184269,
  "witnesses": 18730,
  "levels": 528108,
  "projectors": 18730,
  "kernel": 9188,
  "aggregate": 14895,
  "extremal": 4704,
  "summaries": [
    {
      "N": 30,
      "total": 370,
      "even": 360,
      "contrast": 350,
      "signed": -360,
      "weightedEven": 367.1615740799463,
      "weightedAll": 375.79466652899305
    },
    {
      "N": 45,
      "total": 1078,
      "even": 1016,
      "contrast": 954,
      "signed": -1016,
      "weightedEven": 1021.0432117983695,
      "weightedAll": 1078.8301715620457
    },
    {
      "N": 60,
      "total": 2252,
      "even": 2082,
      "contrast": 1912,
      "signed": -2082,
      "weightedEven": 2097.9381275347573,
      "weightedAll": 2272.9093762694015
    },
    {
      "N": 90,
      "total": 6210,
      "even": 5572,
      "contrast": 4934,
      "signed": -5544,
      "weightedEven": 5794.933239111991,
      "weightedAll": 6451.091943403414
    },
    {
      "N": 120,
      "total": 12264,
      "even": 10766,
      "contrast": 9268,
      "signed": -10626,
      "weightedEven": 11061.11735530219,
      "weightedAll": 12533.180078389149
    },
    {
      "N": 180,
      "total": 31804,
      "even": 27410,
      "contrast": 23016,
      "signed": -26774,
      "weightedEven": 27433.288558360357,
      "weightedAll": 31932.411245987234
    }
  ]
}

Os testes usam aritmética inteira exata para a convolução lambda/mu, Bonferroni e seu erro em prefixos assinados, projetor de paridade, troca U,V, contagem independente da casca e das janelas, equivalência de camadas e comparação do kernel via BigInt. Em vez de logs reais, a massa trapezoidal experimental usa a contagem dos seis níveis s=log k para k=1,2,3,5,8,13; são cortes artificiais de âncoras q<=31 e não simulação dos parâmetros assintóticos P0,Z. Somente as duas colunas ponderadas de diagnóstico em summaries usam ponto flutuante. A forte predominância par nessas pequenas escalas não é evidência da assíntota 1/2. Os testes não certificam a estimativa analítica, o limite ou Lean. Não houve revisão independente, reivindicação de prioridade ou limiar efetivo.

Decisão: aprofundar a obstrução 97 restaurando a paridade par, em vez de insistir na cota triangular. O sinal de lambda(U) é essencial mesmo depois de filtrar a paridade; agora demonstramos cancelamento para a casca larga sem peso, mas não conseguimos localizá-lo nas janelas. Não houve melhoria dos quadrados próprios R_Q, semiprimos ou desigualdade global E_Q/H<2. Legendre e RH permanecem em aberto. Sem merge, force, PR upstream, build remoto oneroso ou despesa externa solicitada.
