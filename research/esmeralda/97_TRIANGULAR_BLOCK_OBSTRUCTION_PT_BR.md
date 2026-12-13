# Etapa 97 — Obstrução quantitativa: divergência pontual da soma triangular de blocos

12/12/2026. Base confirmada 3d5e4a5026f7424bc8d7fb32bac62a665ed4338d (96); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Lidas integralmente 95–96, 35, 82–83; consultadas 39,63,65,77,79–81. A 96 perdeu o sinal lambda(U), depois relaxou liberdade de quadrados e paridade. A decisão desta rodada é testar rigorosamente se o majorante positivo pode ser O(H), não refinar sua constante às cegas. Resultado incondicional, independente de RH e 65/77. Não é uma cota inferior para E_Q.

## 1. Enunciado

Sejam X=n²,N=n+1,H=2n+1, W(t)=30v²(1-v)² com v=(t-X)/H na janela, zero fora. Escreva L=log log n, Z=n^(1/L²), P0=(log n)². Para n suficientemente grande P0<Z<n^(1/200). Para primos P0<p<q<=Z, d=pq, a=log p, b=log q, tau(x)=max(0,min(2a,a+b-|x|)). Defina a massa de testemunhas ORDENADAS

    B(n)=sum_{P0<p<q<=Z} sum_{U,V>=1,P^-(UV)>q}
                              W(dUV) tau(log(U/V)).

Seja B_sf a mesma soma restrita a mu²(dUV)=1, SEM restringir a paridade do número de fatores. Então

    B(n)/H ~ B_sf(n)/H ~ 2 exp(-2 gamma) log log n.              (1)

Gamma é a constante de Euler. O resultado vale para TODAS as bases n tendendo ao infinito, não apenas em média. Mesmo com o filtro primorial Q_*(n)<=n^delta da 82 (delta fixo admissível), estas massas são inalteradas para n grande, pois p>P0 e todos os demais fatores são maiores que p; o maior primo do primorial é O_delta(log n) pelo TNP. Vale também para Q fixo. A constante é aproximadamente 0,63047. Não afirmamos (1) para a soma triangular restrita a paridade par, nem para sum |A(t)|. O majorante RELAXADO efetivamente utilizado na etapa 96 contém B, logo não pode ser O(H) mesmo com o primorial. E restaurar somente a liberdade de quadrados, deixando ambas as paridades, não resolve a divergência.

## 2. Contagem bilateral e Bonferroni

Fixe p,q acima. Para 0<=s<2a, tau(log(U/V))>s equivale, para t=dUV na janela, a

    sqrt(t) exp(s/2)/d < U < sqrt(t) exp(-s/2).

Uma banda externa tem extremos R=n exp(s/2)/d, B=N exp(-s/2); uma interna R'=N exp(s/2)/d, B'=n exp(-s/2). As larguras logarítmicas são a+b-s +/- log(N/n). A interna é positiva para n grande: a+b-s>b-a>=log(1+1/p)>>1/Z>>1/n. Usar extremos abertos ou semiabertos só custa O(1) na contagem de pares divisíveis, pois U>=n/d e o intervalo de V para U fixo tem comprimento <=H/(dU)=O(1). Para qualquer subintervalo J da janela, comprimento h, a contagem C(l1,l2) com l1|U,l2|V numa dessas bandas, dUV in J, satisfaz

    C(l1,l2)=h log(B/R)/(d l1 l2)+O(n^(3/4) log(2n)),          (2)

uniformemente também para a banda interna e l1,l2<=n^(1/25). Verificação da extensão da 96: a parte real da diferença de pisos usa a soma harmônica em U=l1 j e erro O(h/(d l2 R))=O(1). Em bloco U~P, P>=n/(2d), P<=N, a fase k Y/(d l1 l2 j) para extremo Y~n² tem segunda derivada comparável a k Y l1²/(d l2 P³). Pelo teste de segunda derivada,

    |sum exp(2pi i k Y/(d l1 l2 j))|
      << sqrt(k n)+ n^(1/2+1/50+o(1))/sqrt(k),

pois d<=Z²=n^o(1), dP>=n/2 e l2<=n^(1/25). Com corte floor(n^1/4), Erdős–Turán dá discrepância O(n^3/4) por bloco. A integração das partes fracionárias e soma sobre O(log n) blocos dá (2). Nenhuma hipótese de distribuição de primos em intervalos curtos.

Para e livre de quadrados, suportado nos primos <=q, 1_{e|UV} expande-se em 3^omega(e) termos de divisibilidade separada, com densidade g(e)=prod_{r|e}(2/r-1/r²). Use Bonferroni com dois cortes consecutivos de cardinalidade (par e ímpar), ambos da ordem de 100 L, por exemplo k=2 ceil(50 L), k-1. Cada e retido é <=q^k<=Z^k=n^o(1) e o custo dos restos, para cada banda e J, é O(n^(3/4+o(1))) pois no máximo Z^k inteiros e e 3^k=n^o(1). Os polinômios de Bonferroni majoram e minoram o indicador exato P^-(UV)>q, incluindo quando UV=1. O mesmo sanduíche vale para Bernoulli independentes de probabilidades g(r). O erro das densidades truncadas relativamente ao produto

    V(q)=prod_{r<=q}(1-g(r))=prod_{r<=q}(1-1/r)²

em valor absoluto é <=(sum_{r<=q} g(r))^k/k! (diferença dos dois cortes). Mertens dá sum g(r)<=2L+O(1), e k! >= (k/e)^k dá O(exp(-100 L)) para n grande. Como V(q)>>1/log² q >= const/(log n)², o erro é o(V(q)) uniformemente. Para cada uma das bandas obtemos, bilateralmente,

    # pares rugosos = (1+o(1)) h log(B/R) V(q)/d
                                      + O(n^(3/4+o(1))).      (3)

O o(1) é uniforme em p,q,s,J; o termo principal pode ser zero se h=0. O nível de Bonferroni tende lentamente ao infinito, mas todo o suporte e o número de âncoras continuam n^o(1); não usamos uma fórmula de crivo assintótica a nível fixo como igualdade.

Integre os superníveis de W (intervalos, integral de comprimentos H) e de tau (s em [0,2a]). As duas bandas têm larguras integradas 2ab +/- 2a log(N/n), cuja diferença relativa é O(1/(n b)). Os restos somados sobre p,q (no máximo Z²) e integrados (s<=2log Z e W<=15/8) custam n^(3/4+o(1))=o(H). Assim

    B(n)/H=(1+o(1)) sum_{P0<p<q<=Z} (2 log p log q)/(p q) V(q)
                 + o(1).                                    (4)

## 3. Avaliação da soma principal

Mertens dá V(q)~exp(-2 gamma)/log² q uniformemente q>P0->infinito. Por TNP e soma parcial, F(x)=sum_{r>x}1/(r log r)~1/log x e sum_{p<=x} log p/p=O(log x). Portanto a soma de (4) equivale a 2 exp(-2 gamma) vezes

    sum_{P0<p<Z} log p/p [F(p)-F(Z)]
      = (1+o(1)) sum_{P0<p<=Z} 1/p - O(1).

Na última igualdade a parcela F(Z) sum log p/p é O(1), e as aproximações de F(p) são uniformes p>P0; não se subtraem dois equivalentes relativos para estimar um intervalo estreito. Mertens fornece sum 1/p=log log Z-log log P0+O(1)=L-O(log L)~L. Isso prova a primeira equivalência de (1).

## 4. Restaurar a liberdade de quadrados sem perder o principal

Na massa relaxada, p,q ocorrem uma única vez e são os dois menores fatores de t. Uma violação da liberdade de quadrados exige algum primo r>q com r²|UV. Fixe kappa=1/100. Para q<r<=n^kappa, cubra por r²|U, r²|V ou r|U e r|V. São condições suficientes em união para cobrir r²|UV. Descarte a rugosidade somente para majorar o defeito positivo. Por (2), cada uma tem densidade 1/r² e resto O(n^3/4 log n) (l1,l2<=n^(2kappa)<n^1/25). Integre W e a banda externa de tau. O custo principal de todas as falhas pequenas é <= constante vezes

    H sum_{P0<p<q<=Z} (log p log q)/(pq) sum_{r>q} r^-2.

A razão entre este majorante e o principal de (4) é O(sup_{q>P0} log² q/q)=o(1), por sum_{r>q} r^-2<=O(1/q), mesmo somando inteiros r. O custo dos restos é n^(3/4+kappa+o(1))=o(H). Não se necessita de independência entre a rugosidade e o defeito de quadrados.

Para r>n^kappa, há O(H/n^kappa+n^(2/3)) inteiros da janela com um divisor quadrado a², a>n^kappa: até a<=n^(2/3) some H/a²+1, acima fixe t/a²<=O(n^(2/3)), e o intervalo possível de a tem comprimento <=1. Cada t que aparece determina p,q unicamente, e tem no máximo tau_div(t) testemunhas U,V, cada uma com peso O(log n). Pela cota elementar de divisores tau_div(t)<<_epsilon t^epsilon, o peso por t é O(n^(kappa/2)) para n grande (escolher epsilon<kappa/4 e absorver log). O defeito grande é o(H). Portanto B-B_sf=o(H L), provando a segunda equivalência. Não há afirmação de que esses quadrados sejam o termo R_Q da etapa 35: aqui contamos defeitos de liberdade de quadrados numa soma de pares, não Lambda(m) com a²m.

## 5. Significado e decisão

A etapa 96 obteve majorante O(H log log n) relaxando os blocos. Agora provamos que a relaxação positiva usada por ela contém efetivamente massa assintótica >=(2 exp(-2 gamma)+o(1)) H log log n em TODA janela, mesmo após remover fatores primos até O(log n) com o primorial e mesmo restaurando a liberdade de quadrados sem impor paridade. Portanto melhorar a precisão do crivo sobre esse mesmo conjunto relaxado não tornará o majorante O(H). O intervalo de âncoras escolhido é subpolinomial; esta obstrução não estabelece a mesma divergência para cada corte polinomial fixo da redução assinada 80/81. A seleção de paridade par ainda pode reduzir B_sf, e o cancelamento de sinais lambda(U) é descartado por completo em B_sf. Para t livre de quadrados com paridade total ímpar, a troca U,V inverte o sinal, anulando a soma assinada. Para paridade par, a troca preserva o sinal; não há cancelamento automático por essa simetria. A divergência de B_sf não prova divergência da massa absoluta real nem de E_Q, tampouco uma lacuna entre quadrados.

O diagnóstico justifica abandonar a otimização isolada do majorante triangular relaxado. Próxima direção: manter paridade e sinais conjuntamente, ou trabalhar diretamente com a redução assinada a cortes polinomiais (dependente da auditoria de 65/77), em vez de tentar resolver a fronteira absoluta de todas as paridades por um crivo mais preciso. Não houve melhora no orçamento R_Q das etapas 82/83, nem controle E_Q/H<2, revisão independente, certificação Lean, originalidade estabelecida ou limiar efetivo. Legendre e RH permanecem em aberto.

## 6. Referências e testes

Conferidos visualmente nesta rodada Erdős–Turán, On a problem in the theory of uniform distribution I (1948), Teorema III p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf ; Graham–Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2 p.8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf . TNP na forma theta(x)~x: Selberg (1949), eq.(1.1), texto recuperado https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf . Mertens (1874), Ein Beitrag zur analytischen Zahlentheorie, registro original https://geodesic.mathdoc.fr/item/JRAM_1874__78_148244/ consultado; acesso direto via DOI falhou. O enunciado do produto com constante exp(-gamma) foi reconferido na exposição de Lagarias, Euler's constant: Euler's work and modern developments, Teorema 3.3.2, não se alega leitura integral do fac-símile de Mertens. A aplicação de Bonferroni, o orçamento de erro e o diagnóstico da divergência são deduzidos aqui.

Executado efetivamente o corpo run de triangular_block_obstruction_test.js em V8. Saída:
{
  "residuePairs": 45040,
  "crtChecks": 4,
  "bonferroniChecks": 14,
  "windows": 31,
  "integers": 31620,
  "roughPairs": 25832,
  "evenPairs": 12080,
  "oddPairs": 11352,
  "levelChecks": 92266,
  "positiveLevels": 12008,
  "squareChecks": 25832,
  "floorChecks": 2000,
  "diagnostics": [
    {
      "q": 97,
      "mainSum": 0.31050042588867205,
      "normalized": 0.20420357672547207
    },
    {
      "q": 997,
      "mainSum": 0.4984339610686623,
      "normalized": 0.25796059460543236
    },
    {
      "q": 9973,
      "mainSum": 0.6477033187169599,
      "normalized": 0.29175388613789877
    },
    {
      "q": 99991,
      "mainSum": 0.7695860157187696,
      "normalized": 0.3149571573620592
    }
  ]
}

CRT e Bonferroni comparados por contagem exata de resíduos; janelas n=60,90,...,960, âncoras q<=31 (corte artificial), testemunhas U,V ordenadas, condições de nível s=log k e bandas verificadas por BigInt. Defeitos quadráticos comparados à união de quadrados nos blocos ou gcd>1. Contagem por pisos testada com extremos inteiros e divisibilidade. As somas de diagnóstico do principal de (4) para p>=2 e q<=100000 usam ponto flutuante e NÃO simulam P0,Z dependentes de n; não demonstram a assíntota ou um limiar numérico. Os testes não certificam discrepância, TNP, Mertens ou Lean. Nenhum build remoto, merge, force, PR upstream ou despesa externa solicitado.
