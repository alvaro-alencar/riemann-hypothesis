# Etapa 72 — Robert–Sargos: soma conjunta das frequências e dos dois fatores

11/12/2026. Base d5de3cf6c48eec9127ab643febb1fe4241ca0285. Lidos HEAD, 69–71, 67–68 e as etapas 34–35 no commit cab7e815b196141927deb0db14c96c5bd9d8a7af. Abandonamos a soma absoluta de majorantes bilineares por frequência: aplicamos o Teorema 1 de Robert–Sargos simultaneamente à frequência e aos dois fatores. Trata-se de uma aplicação de resultado publicado, sem alegação de originalidade. Não é estimativa trilinear com três fatores primos; a terceira variável é a frequência de Poisson.

## 1. Resultado incondicional

Use as definições de X=n², H=2n+1, w(v)=30v²(1-v)² em [0,1], W(t)=w((t-X)/H), delta(Q)=zeta(2)^(-1) prod_{l|Q} l/(l+1), das Etapas 70–71. Para eps=1/100000, eta=eps/4, Q<=n^eps, pesos complexos separáveis alpha(p), gamma(q) de módulo <=1 arbitrariamente móveis, temos

    sum_{(t,Q)=1} mu²(t) W(t) sum_{p,q distintos, pq in I} alpha(p)gamma(q)
    [na soma interna exige-se pq|t e as bandas abaixo]
      = H delta(Q) sum_{p,q distintos, pq in I,(pq,Q)=1}
                     alpha(p)gamma(q)/[(p+1)(q+1)]
        + O(n^(1-eta)).

Em cada aplicação, uma das geometrias é fixada:

(A) p,q em [n^0.59,n^0.60], I qualquer subintervalo de [n^1.18,n^1.19]. Pares ordenados, repetições excluídas.
(B) p em [n^0.735,n^0.750], q em [n^0.495,n^0.510], I qualquer subintervalo de [n^1.23,n^1.24]. Bandas disjuntas.

A primeira ultrapassa n^1.1 da etapa 70 para fatores comparáveis em expoente, a segunda ultrapassa n^1.16 da etapa 71. Não afirmamos a extensão para toda geometria até n^1.24. A condição (pq,Q)=1 é também implícita na soma física. Nenhuma hipótese RH nem das estimativas centradas 63–65.

## 2. Fonte primária e aplicação exata

O. Robert e P. Sargos, Three-dimensional exponential sums with monomials, J. reine angew. Math. 591 (2006), 1–20, eq. (1.1), p.1, Teorema 1, eq. (1.3), p.2, https://perso.univ-st-etienne.fr/rool6510/robert-2006-crelle.pdf . Ambas páginas conferidas visualmente nesta rodada. Para variáveis h~K,p~P,q~R em caixas (K,2K],(P,2P],(R,2R], coeficientes a(h,p), c(q) de módulo <=1, X_f>1, e expoentes beta=1,gamma=-1,alpha=-1 (alpha(alpha-1)beta gamma !=0), o teorema dá

    |sum a(h,p)c(q)e(X_f (h/K)(P/p)(R/q))|
      <<_sigma (KPR)^(1+sigma)
          [(X_f/(KPR²))^(1/4)+(KP)^(-1/4)+R^(-1/2)+X_f^(-1/2)].

e(x)=exp(2pi i x). Sinal negativo tratado por conjugação, inclusive dos coeficientes. Frequência h=1 isolada: substitua por h'=2, em caixa (1,2] e use X_f=n²/(2bPR), zerando os demais coeficientes. O fator 2 não altera os majorantes. Os demais h são cobertos por caixas (K,2K] com K=1,2,4,..., e cortes individuais são incorporados por coeficientes zero. Para os primos p,q use caixas diádicas inteiras e coeficientes que já incorporam bandas e coprimalidade. Defina D=PR, b=a²e (a da inversão quadrática, e divisor do radical de Q). Então X_f=K n²/(bD)>1 para n grande em ambas geometrias, pois b<=n^(3eps), D<=n^1.24. A fase é precisamente h n²/(bpq), sem aproximação.

## 3. Poisson, inversão e desacoplamento rigoroso do corte de produto

Como nas etapas 66 e 70, inclua p=q temporariamente, pois a massa física livre de quadrados nesse caso é zero. Trunque mu²(t)=sum_{a²|t}mu(a) a<=T=floor(n^eps); a cauda tem suporte em O(H/T+n^(2/3)) inteiros (conte múltiplos para a<=n^(2/3), e para a maior fixe o cofator). Cada t tem O(1) pares admissíveis, tau(t)<<n^(eps/4), logo erro O(n^(1-eta)). Os fatores marcados excedem T, de modo que (a,pq)=1. Mantendo (a,Q)=1 e (pq,Q)=1, expanda coprimalidade por e|rad Q, com mu(e). Poisson em j para W(bpqj) dá

    H/(bpq) sum_{h in Z} what(hH/(bpq)) e(-h n²/(bpq)).

A frequência zero restaurada a>T custa O(H log³ n/T), e a constante de Euler é rho(Q) sum_{(a,Q)=1}mu(a)/a²=delta(Q). Retirar repetições e substituir 1/(pq) por 1/[(p+1)(q+1)] custa O(H n^-0.495 log² n), por soma de recíprocos quadrados. Estes erros são O(n^(1-eta)).

O teorema de Robert–Sargos NÃO admite um corte arbitrário cruzado em p,q; precisamos desacoplá-lo. Em caixa D=PR, y=log(pq/D) pertence a [0,log 4]. Trabalhe com funções periódicas de período 4, representadas em [-1,3]. Para o intervalo I, os produtos inteiros permitidos na caixa são um intervalo de inteiros [l,r] (se vazio, descarte). Construa a função c_I(y) igual a 1 em [log(l/D),log(r/D)], com rampas lineares até 0 em log((l-1/2)/D) e log((r+1/2)/D), e zero fora. Inclusive quando l=r a construção triangular é válida. A função coincide EXATAMENTE com 1_I(pq) nos produtos inteiros da caixa. Tem supremo <=1, variação total <=2, e derivada por partes de variação O(D); suas séries de Fourier satisfazem

    |c_j| << min(1,1/|j|,D/j²), j!=0;
    sum_j |c_j| << 1+log D.

Isto resulta de integração por partes uma vez e uma segunda no sentido de funções com derivada de variação limitada. A função é contínua, série absolutamente convergente, logo coincide em todos os pontos com a função original.

Agora U=bD/H, U>>1 nas bandas. Use uma função C-infinito chi(y), suportada em (-1, 2), igual a 1 em [0,log 4]. A amplitude para cada h na caixa K é

    g_h(y)=chi(y) (H/(bD)) exp(-y) what(h H/(bD) exp(-y)).

Para j=0,1,2, |what^(j)(u)| << (1+|u|)^-3: é a transformada de (-2pi i v)^j w(v), cujos valor e primeira derivada se anulam nas extremidades, e cuja segunda derivada é limitada por partes; a terceira integração inclui termos de fronteira da segunda derivada. Portanto, com V=1+K/U, as normas supremo de g_h, g'_h, g''_h são O(U^-1 V^-3), O(U^-1 V^-2), O(U^-1 V^-1). Seus coeficientes de Fourier ghat_{h,j} (período 4, não confundir com what) têm envelope INDEPENDENTE de h na caixa:

    |ghat_{h,j}| <= B_j,
    B_0 << U^-1 V^-2,
    B_j << U^-1 min(V^-2/|j|, V^-1/j²) para j!=0.

Somando até V e depois a cauda, sum_j B_j << U^-1 V^-2 log(2V). A série converge absolutamente. Multiplicar as duas expansões fornece fatores e((i+j)y/4)=D^(-2pi i(i+j)/4) p^(2pi i(i+j)/4) q^(2pi i(i+j)/4). São separáveis, e ghat_{h,j}/B_j depende apenas de h. Assim os coeficientes exigidos no teorema realmente têm a forma a(h,p)c(q), mesmo com o corte de produto e a amplitude de Fourier originais. O custo total do desacoplamento é O(U^-1 V^-2 log(2V) log(2D)), sem truncagem que perca os pontos de fronteira.

## 4. Somar as caixas de frequência e fechar os expoentes

Fixe sigma=1/10000 no teorema. Para K dyádico, a contribuição majorada é, a menos de log(2D),

    << (KD)^sigma (KD/U) (1+K/U)^-2 log(2+2K/U)
          [(n²/(bD²R))^(1/4)+(KP)^(-1/4)
             +R^(-1/2)+(K n²/(bD))^(-1/2)].

Para j=0,-1/4,-1/2, a soma dyádica de (K/U)(1+K/U)^-2 log(2+2K/U) (K/U)^(sigma+j) é O(1), uniformemente U>=1: os dois extremos são séries geométricas convergentes, já que -1<sigma+j<1. Logo o total sobre h!=0 (conjugação para negativos) na caixa é

    << (UD)^sigma log(2D)
        [D^(1/2)n^(1/2) R^-1/4
          + D^(3/4)n^(1/4) P^-1/4
          + D R^-1/2 + D n^-1/2].

Aqui descartamos fatores b^-1/4 nos dois primeiros termos, por serem <=1; no quarto, U n²/(bD)=n²/H~n. A soma absoluta dos majorantes em caixas de frequências é finita, mas dentro de cada caixa NÃO se soma o módulo individual por h.

No caso A: D<=n^1.19, P,R>>n^.59, expoentes dos quatro termos 0.9475, 0.995, 0.895, 0.69. No caso B: D<=n^1.24, P>>n^.735, R>>n^.495, expoentes 0.99625, 0.99625, 0.9925, 0.74. Constantes diádicas são inócuas. Como U D << n^(1.48+3eps), (UD)^sigma << n^0.00015. Há O(log² n) caixas de fatores e no máximo n^(2eps) escolhas a,e; todos os logs restantes são absorvidos por n^0.001, para n suficientemente grande. Os modos não nulos custam O(n^0.998), menor que O(n^(1-eta)). Juntar as caudas e modo zero fecha a prova.

Geometria geral desse majorante: D~n^(1+s), P~n^p, R~n^r, p+r=1+s. As quatro condições de economia estrita são r>2s (primeira e terceira), p>3s (segunda), s<1/2 (quarta). Para módulos e perdas auxiliares suficientemente pequenos em função da folga, a região é admissível. No caso p=r, o supremo é s=1/5; em alguma geometria assimétrica, s=1/4, pois p+r>5s exige 1+s>5s. Esses são limites da PRESENTE aplicação de Robert–Sargos, não limites de todo método. O alvo s=1/3 não foi atingido.

## 5. Consequência e limites

Para triplo t=pqj na janela, com p,q da geometria B, o terceiro fator primo j tem expoente entre 0.76 e 0.77+o(1), logo todos os pares têm produto >n^1.16 e os três primos são curtos. A incidência B distingue triplos invisíveis nas etapas 70–71. Analogamente à etapa 71, no contramodelo restrito de sinais da etapa 67, a preservação desta incidência positiva até O(n^(1-eta)) limita a massa retirada desses triplos a essa ordem: primos e semiprimos não possuem tais divisores próprios, os outros triplos não recebem massa positiva. Não é uma cota para toda a parcela E_Q. Os triplos aproximadamente n^(2/3) em cada fator permanecem fora da região. A mudança de método permite usar uma entrada clássica mais potente; não pressupõe a inexistência da obstrução da etapa 69. Nenhuma nova cota dos quadrados próprios, nenhuma resolução de Legendre ou RH, nem revisão independente, certificação Lean, originalidade ou limiar efetivo.

## 6. Testes efetivamente executados

robert_sargos_long_marginal_test.js: corpo de run executado em V8 antes da publicação de sua representação textual. Fatoração segmentada e enumeração independente de múltiplos de pares, cortes de potência exatos por BigInt, numeradores de W exatos com denominador H^4. 100 verificações de incidências, 80 somas ponderadas assinadas/não assinadas com quatro Q diagnósticos, 5 verificações de múltiplos de quadrados, 9 verificações geométricas de triplos no setor B, 13332 verificações de rampas de log nos produtos inteiros (ponto flutuante), 8 orçamentos inteiros de expoentes. Os pesos assinados de teste podem exceder 1; são apenas verificações de identidade, não teste da constante analítica. A tabela normalizada usa ponto flutuante, não certificação intervalar. Os Q>1 finitos não estão na faixa assintótica. Os testes não provam o teorema de Robert–Sargos nem verificam a economia assintótica. Resultados (incidências ordenadas; tripleInc conta incidências de triplos, não necessariamente inteiros distintos):

{"n":1024,"ci":0,"P":1,"R":1,"inc":0,"tripleInc":0,"example":null,"actual":0,"main":0}
{"n":1024,"ci":1,"P":4,"R":1,"inc":0,"tripleInc":0,"example":null,"actual":0,"main":0.00022226398813166769}
{"n":4096,"ci":0,"P":2,"R":2,"inc":0,"tripleInc":0,"example":null,"actual":0,"main":0.0000629324122002098}
{"n":4096,"ci":1,"P":10,"R":1,"inc":0,"tripleInc":0,"example":null,"actual":0,"main":0}
{"n":16384,"ci":0,"P":6,"R":6,"inc":2,"tripleInc":0,"example":null,"actual":0.00011416973772294508,"main":0.00010978746128291086}
{"n":16384,"ci":1,"P":25,"R":4,"inc":1,"tripleInc":0,"example":null,"actual":0.00003052965913591437,"main":0.000058467381990398197}
{"n":65536,"ci":0,"P":12,"R":12,"inc":2,"tripleInc":2,"example":[4295061349,701,739,8291],"actual":0.000018801962681012745,"main":0.00005103364707029173}
{"n":65536,"ci":1,"P":78,"R":8,"inc":3,"tripleInc":1,"example":[4294968679,3623,251,4723],"actual":0.00001803922278936339,"main":0.000049079725588430216}
{"n":262144,"ci":0,"P":27,"R":27,"inc":46,"tripleInc":8,"example":[68719480129,1597,1747,24631],"actual":0.00008264033071740352,"main":0.00008724297682634945}
{"n":262144,"ci":1,"P":208,"R":14,"inc":36,"tripleInc":8,"example":[68719564603,9967,523,13183],"actual":0.0000710926219068602,"main":0.00007343110329551842}

Sem merge, PR, build remoto oneroso ou gasto externo solicitado.
