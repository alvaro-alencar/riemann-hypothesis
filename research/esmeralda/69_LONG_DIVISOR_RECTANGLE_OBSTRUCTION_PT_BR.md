# Etapa 69 — Obstrução incondicional à extensão uniforme das marginais conjuntas

11/12/2026. HEAD inicial 170d61a2b96bd8d099ffed0bdcc399b56d481b2e (68). Lidas 66–68 e novamente 34–35 no commit cab7e815b196141927deb0db14c96c5bd9d8a7af. A etapa 67 sugere observar divisores até (n+1)^(4/3), enquanto a 66 estima até n com pesos separáveis arbitrários. Demonstramos que a extensão IRRESTRITA dessa estimativa até a fronteira proposta é falsa, já para dois primos que individualmente são curtos. É uma obstrução física, não uma perturbação artificial de pesos dos inteiros. Não supõe RH nem depende da validade das estimativas 63–68. Sem reivindicação de originalidade.

## 1. Enunciado

I_n=(n²,(n+1)²), H=2n+1 e W_n o kernel da etapa 66. Para subconjuntos disjuntos P_n,Q_n de primos <=n, considere

    M_n = sum_{t in I_n} mu²(t) W_n(t)
               sum_{p in P_n,q in Q_n,pq|t} 1.

Aqui Q_n é um CONJUNTO de primos, não o módulo de coprimalidade (que fixamos em 1). A densidade proposta por uma extensão da etapa 66 seria

    B_n = H/zeta(2) (sum_{p in P_n} 1/(p+1))
                      (sum_{q in Q_n} 1/(q+1)).

Existe, para cada N suficientemente grande, uma escolha de P_n,Q_n em pelo menos 90% das N janelas N<=n<2N, tal que

    n^(1/20)<p,q<=n, n<pq<=n^(4/3),
    M_n=0,
    B_n>H/(1000 log n).

Os pesos alpha_1,alpha_2 são indicadores, portanto separáveis, não negativos e <=1. O desaparecimento da incidência é exato mesmo SEM mu²(t) ou W_n(t). Em particular, para Q (módulo)=1 e I=(n,n^(4/3)], uma extensão uniforme da etapa 66 com erro o(H/log n), ou O(n^(1-eta)) com eta>0, é impossível. A mesma conclusão de falha, com constante positiva possivelmente menor, vale para todo expoente de extensão 1+sigma com sigma>1/20. Não é uma afirmação sobre o nível <=n nem sobre pesos fixos independentes da janela.

## 2. Construção e prova

Fixe a=1/10, b=101/1000, P={p primo: N^a<p<=N^b}, Q={q primo: N/2<q<=N}. São conjuntos disjuntos para N grande. Para cada n de N a 2N-1, chame q de proibido se existir algum p em P e inteiro t em I_n divisível por pq. Denote o conjunto dos proibidos por B(n) e tome G(n)=Q menos B(n). A escolha P_n=P,Q_n=G(n) dá M_n=0 por definição, inclusive para todos os múltiplos não livres de quadrados.

A geometria é uniforme: p>N^a>(2N)^(1/20) para N suficientemente grande, q>N/2, ambos <=n; pq>(N/2)N^a>2N>=n; e pq<=N^(1+b)<=n^(4/3).

Contando pares (n,q) proibidos por uma união de incidências, sem exigir primalidade do cofator e permitindo repetições na majorante,

    L_N := sum_{N<=n<2N} |B(n)|
       <= sum_{p in P,q in Q} #{t: N²<t<4N², pq|t}
       <= 3N² (sum_P 1/p)(sum_Q 1/q)+|P||Q|.

A primeira desigualdade vale porque as janelas abertas são disjuntas; os quadrados intermediários podem ser incluídos no lado direito. A segunda é o erro elementar de pisos, no máximo 1 por par.

Pelo TNP e somação parcial,

    |Q| ~ N/(2 log N),
    sum_Q 1/q = (log 2+o(1))/log N,
    sum_P 1/p = log(b/a)+o(1).

Para a última fórmula, escreva a soma em (u,v] como pi(v)/v-pi(u)/u+integral_u^v pi(x)/x² dx, u=N^a,v=N^b. A aproximação do TNP é uniforme para x>=u, a integral de 1/(x log x) vale log(b/a), e os termos de fronteira são o(1). Para Q a mesma integração (ou integração de 1/log x) fornece a fórmula com erro o(1/log N); os termos de fronteira se cancelam à ordem principal. Como |P|<=N^b e |Q|=O(N/log N), o erro de pisos é o(N²/log N). Resulta

    limsup L_N/(N |Q|) <= 6 log 2 log(b/a).

Se |G(n)|<|Q|/2, há mais de |Q|/2 proibidos. Logo o número de tais janelas é <=2L_N/|Q| e

    liminf (1/N) #{n: |G(n)|>=|Q|/2}
       >= 1-12 log 2 log(101/100) > 0.916.

Usamos log 2<0.7 (a série de exp(0.7) até grau 3 já excede 2) e log(101/100)<0.01. Isto garante pelo menos 90% para N suficientemente grande; não há limiar efetivo calculado.

Nas janelas selecionadas,

    sum_G(n) 1/(q+1) >= |Q|/(2(N+1))
                         = (1+o(1))/(4 log N),
    sum_P 1/(p+1)=log(101/100)+o(1).

A correção 1/p-1/(p+1) soma O(N^-a). Assim, uniformemente nessas janelas,

    B_n log n/H >= zeta(2)^(-1) log(101/100)/4-o(1)>1/1000

para N grande. De fato zeta(2)^(-1)=6/pi²>0.6, usando pi<22/7, e log(1+x)>=x/(1+x), que dá log(101/100)>=1/101. O limite inferior da constante excede 0.00148. A discrepância tem sinal NEGATIVO: M_n-B_n=-B_n. Isso prova a impossibilidade de extensão, na própria escala de contagem de primos. Não se usa qualquer informação sobre primos da janela.

Para qualquer sigma>1/20, escolha 1/20<a<b<min(1,sigma), com b/a suficientemente próximo de 1 para 12 log 2 log(b/a)<0.1. A mesma prova dá uma fração >0.9 e constante positiva zeta(2)^(-1)log(b/a)/4 (pode-se reduzi-la por um fator 2 para uma desigualdade eventual). Agora pq<=n^(1+sigma). A escolha dos pesos pode depender de n, como explicitamente permitido na etapa 66. A prova, por ser incondicional, continua válida sob RH.

## 3. O que se deve e não se deve concluir

A etapa 67 demonstra que o mecanismo específico de triplos invisíveis desaparece quando se observam todas as incidências até (n+1)^(4/3). Mas a etapa 69 mostra que NÃO se pode obter esse acesso estendendo a norma de corte uniforme da etapa 66 para todos os pares de fatores curtos: os próprios dados aritméticos possuem retângulos sem incidência cuja densidade esperada é de ordem H/log n.

A obstrução vem da faixa q comparável a n, onde cada q divide somente O(1) inteiros de uma janela. A seleção de colunas vazias é legítima na uniformidade em pesos arbitrários. Ela não é um contramodelo de paridade que remova primos; não altera qualquer inteiro nem implica a existência de uma lacuna de primos. Não invalida o certificado da etapa 68, nem demonstra impossibilidade para pesos suaves pré-fixados ou para fatores equilibrados p,q<=n^(1-delta) com delta>0 fixo. A extensão para pares equilibrados pode ser investigada, assim como desigualdades de uma só direção ou controle da capacidade local com pesos fixos, evitando a uniformidade impossível. Também não deduzimos uma cota para a parcela par física E_Q ou uma melhoria na cota de quadrados próprios. A escolha metodológica é abandonar a extensão irrestrita, não a redução das etapas 34–35.

Fonte primária de contexto, conferida visualmente: A. Granville, Sieving intervals and Siegel zeros, Acta Arithmetica 205 (2022), pp.1–19, em particular p.2, DOI 10.4064/aa201002-25-6, https://dms.umontreal.ca/~andrew/PDF/SievingSiegel.pdf . O artigo distingue condições de distribuição do crivo e capacidade de detectar primos (exemplos de Selberg e Iwaniec). A obstrução de retângulos acima foi deduzida diretamente por pisos e TNP, não é um teorema atribuído a Granville; sua hipótese sobre zeros de Siegel não é utilizada.

## 4. Testes realmente executados

short_divisor_rectangle_obstruction_test.js: corpo de run executado duas vezes em V8 nesta rodada, sem alegação de execução Node separada. Usamos blocos de bases 256,1024,4096,8192 e a banda diagnóstica N^0.25<p<=N^0.30 (não a banda assintótica estreita 0.1–0.101, que não é povoada adequadamente nessas escalas). Q=(N/2,N] em primos. Enumeramos múltiplos de pq no bloco, excluindo quadrados; confrontamos independentemente cada contagem (n,q) com a soma das diferenças exatas de pisos sobre P. Os inteiros são seguros na escala testada e os cortes geométricos d³<=N⁴ foram conferidos em BigInt. Contagens e verificações de ausência são exatas; reciprocidades e logaritmos diagnósticos são ponto flutuante.

4928256 comparações de contagem por (n,q), 8729344 avaliações das diferenças de pisos, 1281 verificações de geometria, 6351 verificações numéricas de densidade inferior e 12 verificações de bloco, todas passaram.

|N|P|#Q|pares proibidos|janelas com >= metade de Q disponível|fração dessas janelas|maior B_n log(n)/H|
|---:|---|---:|---:|---:|---:|---:|
|256|5|23|4710|9|0.035156|0.043607514|
|1024|7|75|45506|284|0.277344|0.038666336|
|4096|11|255|396375|3846|0.938965|0.029181416|
|8192|11,13|464|2159376|2212|0.270020|0.043658069|

Exemplo finito: n=261, P={5}, G(n)={131,139,151,179,181,191,197,199,223,227,229,233,239,241,251}. Nenhum produto pq divide um inteiro da janela; o conjunto G(n) foi reconstituído independentemente pelos pisos. Os percentuais finitos oscilam e não certificam a afirmação assintótica de 90%; esta usa outra banda de expoentes e é provada separadamente.

Não houve revisão independente, certificação Lean, limiar efetivo ou verificação de originalidade. Legendre e RH permanecem em aberto. Nenhum merge, PR, build remoto oneroso ou gasto externo solicitado.
