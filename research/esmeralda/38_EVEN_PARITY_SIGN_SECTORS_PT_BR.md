# Etapa 38 — Geometria dos sinais: quatro fatores negativos e seis fatores positivos

10/12/2026. Continuação das Etapas 35 e 37, publicada após a Etapa 36 concorrente. Resultados em texto incondicionais. Não é prova de Legendre ou RH, nem alegação de originalidade. Testamos se E_Q pode ser limitado descartando compostos de quatro ou mais fatores. Há cancelamento estrutural, mas também um setor positivo de ordem principal.

## 1. Fator primo grande

Para l na janela aberta,

    A(l)=sum_{d|l} lambda(d) max(log l-2 log d,0).

Se l=p m, p>n primo, então m<=n, e p é o único primo >n, de expoente 1. Os divisores curtos são exatamente os divisores de m. Se lambda(l)=1, então lambda(m)=-1 e m não é quadrado. Das identidades das Etapas 31 e 35,

    A(l)=-2 sum_{d|m} lambda(d)log d
        =2 sum_{a²|m} Lambda(m/a²)>=0.

Se m é livre de quadrados, o termo é zero salvo quando m é primo. Portanto no setor livre de quadrados de paridade par com um primo >n só os semiprimos têm contribuição não nula. Com fatores repetidos, m pode ter único primo de expoente ímpar e a redução não é diretamente para semiprimos.

## 2. Sinal exato para quatro primos distintos

Se l é produto de quatro primos distintos, com logaritmos ordenados a<=b<=c<=d e L=a+b+c+d, então

    A(l)=-4 max(0,min(a,L/2-d))<=0.

Se d>L/2, a seção 1 dá zero (o cofator tem três primos distintos). Se d<=L/2, os quatro termos de um fator somam 2L com sinal negativo e o termo vazio é L. Os três pares complementares de subconjuntos de dois fatores contribuem o valor absoluto de L menos duas vezes a soma de seus logaritmos. Usando (a,b),(a,c),(a,d), com a+b,a+c<=L/2,

    A(l)=-L+(L-2(a+b))+(L-2(a+c))+abs(L-2(a+d))
         = -4a se a+d<=L/2;
           4d-2L caso contrário.

Isso coincide com a fórmula, inclusive nas fronteiras. Não vale diretamente para fatores repetidos, pois os divisores não correspondem a subconjuntos de fatores rotulados.

## 3. Seis primos distintos balanceados

Para seis logaritmos a_i>0, L=sum a_i, se todo par tem soma <=L/2,

    A(l)=2L-sum_{S de 3 índices, 1 em S}|L-2 sum_{i em S}a_i|.

Os termos de 0,1,2 fatores totalizam L-4L+5L=2L; os termos de 4,5,6 têm parte positiva nula. Os vinte termos negativos de 3 fatores formam dez pares complementares, cuja soma de partes positivas é um valor absoluto. Se a_i estão em [(1-delta)t,(1+delta)t], delta<=1/12, a condição dos pares é satisfeita e

    A(l)>=12(1-delta)t-60 delta t>=6t>0.

Na seção 2, quatro logaritmos na mesma faixa dão A(l)<=-3t. O sinal não é monotônico em Omega. Exemplo real: l=11*13*17*19*23*29=30.808.063, n=5550, coprimo com 210; A(l) aproximadamente 27,30662967 e log l aproximadamente 17,24328700.

## 4. Ambos os setores têm contribuição de ordem N² por bloco

**Proposição.** Fixe q>=1, c reduzido mod q, e w(v)=30v²(1-v)², ou qualquer kernel contínuo não negativo estritamente positivo em (0,1). Incondicionalmente, para N suficientemente grande,

    sum_{N<=n<2N} sum_{l=c mod q, l livre de quadrados, Omega(l)=4}
                      W_n(l) [-A(l)] >>_{q,w} N²,

    sum_{N<=n<2N} sum_{l=c mod q, l livre de quadrados, Omega(l)=6}
                      W_n(l) max(A(l),0) >>_{q,w} N².

A segunda é para a PARTE POSITIVA, não para a soma assinada completa. São cotas macroscópicas, não uniformes em cada janela. Portanto nenhuma dessas partes pode ser descartada como o(H_n) uniforme.

Prova: para r=4 ou 6, escolha r-1 primos distintos em [N^alpha,N^beta], alpha=2/r-1/200, beta=2/r-1/400. Seja m seu produto não ordenado. Escolha o último primo P em (N²/m,4N²/m) na classe reduzida c m^(-1) mod q. Todos os fatores iniciais são coprimos com q para N grande. P é maior que eles, pois log P/log N>=2/r+(r-1)/400>beta. Os r logaritmos estão em [(1-1/12)t,(1+1/12)t] para N grande, t=(2/r)log N: o maior desvio relativo, para r=6, é 0,075+O(1/log N)<1/12. Os produtos são livres de quadrados em (N²,4N²) e não se duplicam, por fatoração única e pela escolha do maior primo. O sinal correspondente tem magnitude >=c_r log N.

PNT em progressões de módulo fixo aplicado a (y,4y), y=N²/m, dá >>_q y/log N escolhas de P, uniformemente porque y tende uniformemente a infinito e há finitas classes reduzidas. Por Mertens, sum_{N^alpha<=p<=N^beta}1/p tende a log(beta/alpha)>0. A soma de 1/m sobre produtos não ordenados de r-1 primos distintos é limitada inferiormente por constante positiva: expanda a potência (sum 1/p)^(r-1), retire termos com alguma igualdade, de erro O_r((sum 1/p²)(sum 1/p)^(r-3))=o(1), e divida por (r-1)!. Logo existem >>_q N²/log N produtos.

Verifique agora o kernel, que zera nos quadrados. Todos os produtos são livres de fatores <=z=N^(1/4). Para qualquer intervalo real de comprimento h, Selberg dá

    #{l no intervalo: P^-(l)>z} << h/log z+z².

A forma deslocada segue da mesma prova quadrática com #múltiplos de [d,e]=h/[d,e]+O(1), pesos ótimos de módulo <=1 e sum_{d<=z, livre de quadrados}1/phi(d)>>log z. A constante é independente da posição e do comprimento do intervalo. Para delta fixo em (0,1/2), as duas faixas de comprimento delta H_n junto aos extremos das N janelas contêm O(delta N²/log N+N^(3/2)) inteiros rugosos, uniformemente em delta, pois sum H_n=3N². Escolha delta suficientemente pequeno em função da constante inferior anterior. Restam >>_q N²/log N produtos na faixa física [delta,1-delta]. O mínimo de w nessa faixa é positivo. Cada produto pesa >>_{q,w} log N. Isso prova ambas as cotas. Não há limiar de Legendre nem sinal líquido de E_Q deduzido.

Referências: Z. Rudnick, Selberg's sieve - an introduction, pp. 4–5, https://www.math.tau.ac.il/~rudnick/courses/sieves2015/selbergsieveintro.pdf ; Primes in arithmetic progressions: fixed modulus, §2 p.2, https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf (páginas principais verificadas visualmente). R. C. Vaughan, Math 571, Chapter 1 Elementary Results, Theorem 19 (Mertens), https://personal.science.psu.edu/rcv4/571s25/Class571-01.pdf (texto recuperado, screenshot retornou erro). As entradas são clássicas; as deduções acima não pressupõem RH.

## 5. Decisão

A contribuição livre de quadrados de E_Q tem semiprimos positivos, Omega=4 não positivo e Omega>=6 sem sinal global estabelecido. Os positivos livres de quadrados com Omega>=6 estão no setor de fatores <=n, e não podem ser descartados por uma cota o(H) da parte positiva. Os não livres de quadrados devem ser tratados separadamente: a cota da Etapa 35 é para R_Q, NÃO para a parte de E_Q com fatores repetidos.

Para fechar a rota E_Q, falta uma cota que combine os semiprimos com compensação entre os setores de quatro, seis e mais fatores. A Etapa 36 reduz o problema aos cofatores longos; a Etapa 37 dá equações locais de cancelamento, não uma cota suficiente para B_short ou E_Q. Próxima direção: procurar estimativas que conservem os sinais nas somas truncadas de cofatores, em vez de majorar cada setor pelo módulo. Não se presume que isso seja suficiente.

## 6. Execução efetiva

Código local_residue_sign_test.py (biblioteca padrão Python). Comandos executados:

    python local_residue_sign_test.py --test
    python local_residue_sign_test.py

9/9 testes aprovados em 0,066 s. Congruências, fatores de Euler, mistura de quadrados, CRT, quatro e seis fatores e fator grande verificados com aritmética inteira/racional e pesos aditivos inteiros. Fatoração segmentada comparada à força bruta. Exemplo real de seis fatores usa logaritmos flutuantes para a desigualdade, geometria e coprimalidade inteiras. Nenhum teste certifica as assíntotas. Hash Git local do código efetivamente executado: de91221cd95839597d5dba2d5da522fe2ece83fa.

Cinco janelas, n=512,2048,8192,32768,65536, 218.112 inteiros segmentados, última termina em 65537²=4.295.098.369, não crivo integral. Kernel beta(3,3). E_210/H decomposto:

| n | livre de quadrados Omega=2 | Omega=4 | Omega=6 | Omega>=8 | não livre de quadrados | total |
|---:|---:|---:|---:|---:|---:|---:|
|512|0.88632075|-0.02368246|0|0|0.00021232|0.86285060|
|2048|1.02484174|-0.03724002|0|0|0.00311453|0.99071625|
|8192|1.12533820|-0.07444426|0|0|0.00987116|1.06076510|
|32768|1.11242134|-0.11382925|0.00056919|0|0.01856706|1.01772834|
|65536|1.13983209|-0.13314697|0.00136984|0|0.02227517|1.03033013|

Nas duas últimas janelas houve, respectivamente, 1 e 6 inteiros coprimos com 210 livres de quadrados de Omega=6; a soma positiva coincidiu com a assinada nas casas exibidas. Não extrapolamos a magnitude diminuta da amostra. O limiar necessário para eventual lacuna continua 1.9374541-o(1).

Para q=12, limites de A/H nas classes 0 a 11:

    0.09138523,0.54831136,0,0.13707784,0.36554090,0.54831136,
    0,0.54831136,0.36554090,0.13707784,0,0.54831136.

Em n=65536:

    0.09242586,0.54439115,0.00170674,0.13580566,0.36272923,0.54532001,
    -0.00018123,0.54809439,0.36372935,0.13842231,0.00058382,0.54584694.

Classes 2,6,10 têm v_2(l)=1 e termo principal zero. Os erros observados não são certificados nem efetivos. Sem merge, PR, build remoto ou gasto. Main e prova upstream preservadas. Originalidade, revisão independente e Lean pendentes. Legendre permanece em aberto.
