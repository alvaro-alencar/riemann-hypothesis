# Etapa 30 — Crivo de Selberg com nível n^(1/4-epsilon) e constante explícita de semiprimos

10/12/2026. Continuação de 7f7ad8364e4b9a909ac813b89c65e341f998e1ee (Etapa 29). Demonstração em texto, incondicional, de uma cota superior. Não é prova de Legendre; prioridade e revisão independente não estabelecidas. Não usa RH nem o teorema anunciado por Ross. O PDF integral de Ross no Zenodo retornou erro de acesso nas tentativas desta rodada; portanto não foi auditado.

## 1. Enunciado e comparação pretendida

Fixe 2/3<theta<1, X=n², H=2n+1, B=(n+1)², z=n^theta. Seja T_theta(n) o número de semiprimos pq na janela aberta (X,B), p,q primos, z<p<=n<q. Cada composto nessa janela sem fator primo <=z é exatamente um desses semiprimos, para n suficientemente grande, pois z³>B e não há quadrados na janela. Escreva u_n=H/(2 log n).

**Proposição:** incondicionalmente,

    limsup_{n->infty} T_theta(n)/u_n <= 64(1-theta).

O resultado não afirma que o limsup seja atingido. Ele melhora a explicitação dos parâmetros da Etapa 21, mas é numericamente mais fraco que a cota anunciada por Michael Ross, An Explicit Semiprime-Tail Bound in Square-Root Intervals and a One-Hypothesis Reduction for Primes in [4n²−n,4n²+n], Zenodo, v4, 16/09/2026, https://doi.org/10.5281/zenodo.22782458. O resumo anuncia (8/3) log((2-theta)/(5theta-4)) para theta>4/5, e extensão a intervalos de escala sqrt(x). Conferimos o resumo e o índice https://aixiv.online/abs/2609.03098 , não a prova. A página do autor https://michaelmross.github.io/ menciona o nível de Fouvry–Iwaniec x^(5/8). O repositório público https://github.com/michaelmross/Legendre/tree/main/Jn-tail foi consultado quanto aos arquivos disponíveis; não reproduzimos seu resultado nem validamos esse nível. A presente demonstração utiliza somente técnicas clássicas de primeira/segunda derivada, Erdős–Turán e crivo de Selberg.

## 2. Contagem com divisibilidade, mantendo dependência dos módulos

Para (Y1,Y2] contido em [X,B], h'=Y2-Y1, defina

    C(q1,q2)=sum_{z<a<=n, q1|a} (floor(Y2/(a q2))-floor(Y1/(a q2))).

Seja e livre de quadrados, q1,q2|e e q1 q2>=e. Precisaremos de e<=D² com D=floor(n^(1/4-eps)), 0<eps<1/4 fixo. O termo não arredondado é

    (h'/(q1 q2)) log(n/z) + O(H/z).

Isto segue da soma harmônica sobre a=q1 j; o erro na soma de 1/a é O(1/z) quando q1<=z (vale em nossa faixa). A subtração dos pisos deixa diferenças de partes fracionárias. Particione a em O(log n) blocos [P,2P], com P entre z/2 e n (eventuais cortes nas extremidades). Para Y=Y1 ou Y2, a fase f(j)=ell Y/(q1 q2 j) tem j~P/q1. Denote

    A=q2 P²/(Y q1),
    K*=P q2^(1/3)/(Y^(1/3) q1^(2/3)).

O teste de primeira derivada de Kusmin–Landau dá, para 1<=ell<=A/2,

    |sum_j exp(2pi i f(j))| << A/ell,

pois o módulo da derivada está entre ell/(4A) e ell/A<=1/2 e é monotônico. Para ell>A/2, usamos a estimativa de segunda derivada de van der Corput, que fornece

    |sum_j exp(2pi i f(j))|
      << sqrt(ell Y/(q2 P)) + sqrt(q2 P³/(ell Y q1²)).

Referências de entrada conferidas visualmente: S. W. Graham, G. Kolesnik, Van der Corput's Method of Exponential Sums, Theorems 2.1–2.2, pp. 7–8, https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf . A forma clássica de Erdős–Turán é a mesma usada nas Etapas 19,21,23.

Se K*<2, a cota trivial O(P/q1+1) já é O(Y^(1/3)/(q1 q2)^(1/3)+1). Caso contrário tome K=floor(K*)>=2. A discrepância absoluta dos pontos {Y/(a q2)} do bloco é limitada por

    O((P/q1+1)/K + sum_{ell<=K} |sum exp(2pi i f)|/ell).

A soma de partes fracionárias menos 1/2 é limitada pela mesma discrepância (integração dos indicadores de intervalos). Nas frequências baixas, a primeira derivada dá O(A). Nas frequências altas, o primeiro termo da segunda derivada custa O(sqrt(Y/(q2 P))*sqrt(K)); o segundo custa

    O(sqrt(q2 P³/(Y q1²)) * min(1,A^(-1/2)))
      = O(sqrt(P/q1)).

Como K* equilibra os dois termos (P/q1)/K e sqrt(Y K/(q2 P)), a cota total para o bloco é

    O(Y^(1/3)/(q1 q2)^(1/3) + sqrt(P/q1) + A + 1)
      = O(n^(2/3)e^(-1/3)+n^(1/2)+e).

No caso trivial K*<2, a mesma última cota vale. A dependência e^(-1/3) e o uso da primeira derivada para as frequências que poderiam ter uma segunda derivada demasiado pequena são essenciais. Somar blocos e os dois extremos produz

    C(q1,q2) = h'/(q1 q2) log(n/z)
      + O((n^(2/3)e^(-1/3)+n^(1/2)+e+n^(1-theta)) log(2n)).

A estimativa é uniforme em Y1,Y2, inclusive subintervalos muito curtos. Não há coeficientes de primos ou de Möbius dentro da soma exponencial nesta passagem: trata-se da contagem de pares de inteiros com divisibilidade.

## 3. Crivo de pares de dimensão 2: erro total

Denote C_e o número de pares de inteiros positivos (a,b) com z<a<=n, Y1<ab<=Y2 e e|ab. Expandir

    1_{p|ab}=1_{p|a}+1_{p|b}-1_{p|a,p|b}

para cada p|e produz 3^omega(e) parcelas com q1,q2|e e q1 q2>=e. Logo

    C_e = h' log(n/z) g(e) + R_e,
    g(p)=2/p-1/p²,
    |R_e| << 3^omega(e)(n^(2/3)e^(-1/3)+n^(1/2)+e+n^(1-theta))log(2n).

Use pesos de Selberg lambda_d sobre d livres de quadrados <=D, com lambda_1=1 e |lambda_d|<=1 (construção exata no §4). Para pares de primos p,q>z>D, o quadrado (sum_{d|pq}lambda_d)² vale 1, e nos demais pares é não negativo. Portanto a contagem de semiprimos na região é majorada por sum_{d1,d2<=D}lambda_d1 lambda_d2 C_[d1,d2], onde os índices são livres de quadrados.

As somas de 3^omega([d1,d2]) e de 3^omega([d1,d2])[d1,d2] são O(D² log^4(2D)) e O(D^4 log^4(2D)), respectivamente, porque 3^omega(d)<=tau_3(d) e o somatório de tau_3 até D é O(D log²(2D)). Para a primeira parcela, agrupe pelo máximo divisor comum m e escreva d1=m a, d2=m b. Como e=mab,

    sum_{d1,d2<=D} 3^omega(e)e^(-1/3)
      <= sum_{m<=D} 3^omega(m)m^(-1/3)
           [sum_{a<=D/m} 3^omega(a)a^(-1/3)]²
      << D^(4/3)log^4(2D) sum_{m>=1}3^omega(m)m^(-5/3)
      << D^(4/3)log^4(2D).

A última série converge por comparação com tau_3. A cota da soma interna segue de soma parcial. Assim o erro total é

    O((n^(2/3)D^(4/3)+n^(1/2)D²+D^4+n^(1-theta)D²)log^5(2n)).

Para D=floor(n^(1/4-eps)), todos os expoentes de n são estritamente menores que 1, uma vez que theta>2/3 e eps>0. Em particular, o erro é o(n/log n). Isso justifica o nível D²=n^(1/2-2eps) dos módulos (D é o corte dos pesos quadráticos). Não confundimos esse nível com x^(5/8) anunciado por Ross, onde x=n²; o nível de módulos aqui corresponde a x^(1/4-eps). As duas escalas têm normalizações diferentes.

## 4. Constante exata do crivo de Selberg

Defina h(d)=mu(d)^2 prod_{p|d} g(p)/(1-g(p)), h(1)=1, e G(D)=sum_{d<=D}h(d). Para d livre de quadrados <=D ponha

    lambda_d = mu(d) h(d)/g(d) * G_d(D/d)/G(D),
    G_d(v)=sum_{m<=v,(m,d)=1} h(m).

Para os demais índices ponha lambda_d=0. Tem-se |lambda_d|<=1: G(D) inclui todos os produtos a m, a|d, (m,d)=1, m<=D/d, de forma distinta, e suas massas somam (prod_{p|d}(1+h(p))) G_d(D/d)=(h(d)/g(d))G_d(D/d). Além disso lambda_1=1.

A identidade diagonal clássica do crivo é

    sum_{d,e}lambda_d lambda_e g([d,e])
      = sum_{r<=D, livre de quadrados} h(r)^(-1) y_r²,
    y_r=sum_{d<=D,r|d} lambda_d g(d).

Ela decorre de g([d,e])=g(d)g(e) sum_{r|(d,e)} 1/h(r) nos índices livres de quadrados. Os pesos acima são a inversão de Möbius de y_r=mu(r)h(r)/G(D); logo o valor da forma é 1/G(D). Referência clássica conferida visualmente: notas de James Maynard, Selberg's sieve, p. 69, https://wiki.epfl.ch/tan-tnt/documents/TNT%202014-2015/Maynard_Chap_4.pdf . A verificação também é feita aqui exatamente para pequenos D.

Para nossa densidade g, temos h(p)=(2p-1)/(p-1)². O produto local da série de h multiplicado pelo inverso da série de tau(n)/n é

    (1+h(p) p^(-s))(1-p^(-1-s))².

Escreva A(n) para os coeficientes do produto. No primo as três parcelas não constantes têm coeficientes h(p)-2/p=O(p^-2), 1/p²-2h(p)/p=O(p^-2), h(p)/p²=O(p^-3). Consequentemente sum |A(n)|(1+log² n)<infinito (pode-se usar convergência absoluta de sum |A(n)| n^a para 0<a<1/2). No ponto s=0, cada produto local é exatamente 1, logo sum A(n)=1. Pela identidade de convolução e pela estimativa elementar

    sum_{m<=y} tau(m)/m = (1/2)log² y+O(1+log y),

obtemos G(D)=(1/2)log² D+O(log(2D)). A estimativa elementar segue somando 1/(a b) para ab<=y, usando a série harmônica e soma parcial. Este cálculo é a razão de não aparecer uma constante de produto de primos desconhecida no termo principal.

## 5. Conclusão e comparação

Tome a janela inteira; majorar usando (X,B] em vez de (X,B) não afeta a contagem de semiprimos distintos. Pelos §§3–4,

    T_theta(n) <= H log(n/z)/G(D) + o(n/log n)
      = [2(1-theta)/(1/4-eps)²+o(1)] H/log n.

Dividindo por u_n=H/(2 log n), o limsup é <=4(1-theta)/(1/4-eps)² para todo eps>0 fixo. Somente DEPOIS do limsup deixe eps tender a zero. Isso prova a constante 64(1-theta); não se escolheu eps variável com n. O resultado permanece válido em subintervalos com comprimento h' substituindo H no termo principal e resto o(n/log n), uniforme nos extremos, antes desse limite em eps. Portanto pode ser ponderado por um kernel físico fixo, não negativo, unimodal e de integral 1, mediante superníveis, como na Etapa 21. Não foi calculado limiar efetivo para o resto.

## 6. Condição adicional de números rugosos

Defina R_theta(n) como o número de inteiros na janela aberta sem fator primo <=n^theta. Para theta>2/3 fixo,

    #primos na janela = R_theta(n)-T_theta(n)

exatamente para n grande. O valor macroscópico esperado de R_theta(n)/u_n é 1+log((2-theta)/theta): trata-se de 1 para os primos, e a integral de Mertens para os semiprimos, integral_theta^1 2/(u(2-u)) du=log((2-theta)/theta), por PNT e soma de reciprocais de primos em um bloco grande. Isso não prova a hipótese local para R_theta. Pela proposição, uma hipótese de limite inferior pontual no valor macroscópico implica existência para theta>theta_0, onde theta_0 resolve

    64(1-theta)=1+log((2-theta)/theta).

Numericamente theta_0=0.9838709226173294. Para theta=0.99, bastaria liminf R_theta(n)/u_n>0.64, sem exigir o valor macroscópico integral 1.0200006667. A igualdade não pode ser usada sem margem. O resumo de Ross anuncia uma constante mais forte e limiar 0.93930482; não a validamos.

Não é um caminho que deduza a cota inferior de rugosos de RH. É precisamente nessa cota inferior que reaparece a paridade do crivo. Nenhuma alegação de superar a literatura ou resolver o problema de positividade foi feita. Em particular a cota de semiprimos não estima as configurações intermediárias de menor fator n^(1/4)..n^theta das etapas anteriores; trabalha com o corte alto alternativo de Ross.

## 7. Testes locais reais

    python research/esmeralda/semiprime_selberg_test.py --test
    python research/esmeralda/semiprime_selberg_test.py

A primeira execução teve 1 falha em 6 testes: prod de uma lista vazia retornava o inteiro 1 e h(1)/g(1) convertia para float, apesar dos outros valores serem frações. Corrigimos g e h para iniciar o produto em Fraction(1), reexecutamos 6/6 testes em 0.017 s. Os testes verificam os pesos ótimos e suas magnitudes, a identidade de Euler, a expansão de divisibilidade, o majorante quadrático, os expoentes e o limiar. Não certificam as estimativas assintóticas de somas exponenciais ou o limiar efetivo.

Hash Git do código local executado: e8901874c562e8d16b04a665aaed44c72657a541.

| theta | cota 64(1-theta) | valor macroscópico de rugosos | cota anunciada por Ross (não auditada) |
|---:|---:|---:|---:|
|0.95|3.2|1.100083459|0.897259298|
|0.98|1.28|1.040005335|0.333768381|
|0.985|0.96|1.030002250|0.247600411|
|0.99|0.64|1.020000667|0.163316334|
|0.995|0.32|1.010000083|0.080814265|

Diagnóstico adicional: crivo exato até 1025²=1.050.625. Para theta=0.9, contagens dos semiprimos T_theta(n) em n=64,128,256,512,1024: 4,4,9,18,23. A razão T/u é respectivamente 0.25791523,0.15103596,0.19456763,0.21910213,0.15561137. São amostras finitas, sem afirmação de uniformidade. A estimativa de Selberg é de limite superior e pode ser muito frouxa.

## 8. Decisão

O avanço desta rodada é a constante superior incondicional obtida com uma prova de nível de crivo mais alto que o da Etapa 21, mantendo o decaimento em e dos restos. Não houve cota inferior nova para números rugosos e a cota de Ross é mais forte se válida. Para a próxima investigação, avaliar se as estimativas sobre Liouville ou convoluções que preservam paridade fornecem algum ganho pontual na cota inferior de rugosos; caso não, suspender a tentativa de obter Legendre via crivo superior isolado. A auditoria da demonstração formal de RH continua separada.

Main e prova upstream preservadas. Nenhum build remoto, merge, PR upstream ou gasto externo iniciado. Formalização Lean, revisão independente e originalidade científica não estabelecidas.
