# Etapa 68 — Cobertura dual logarítmica do hipergrafo e déficit de capacidade

11/12/2026. HEAD inicial c48f3a19b9059b68ef0fe6efa5c13bea74a73551. Lidas 66–67 e 58; ponto de partida 34–35 conforme documentação prévia. Seguimos a proposta de dualidade da etapa 67. Obtemos uma cota pontual para a capacidade do contramodelo restrito e uma margem positiva rigorosa no agregado, sem RH. Não é uma cota para toda a parcela física E_Q nem prova de Legendre.

## 1. Cobertura dual explícita

Na janela n²<t<(n+1)², use W, A, A0, D>=n e z da etapa 67. Sejam x_l>=0 as massas retiradas dos primos, u_{pq} as massas adicionadas aos semiprimos admissíveis, a_T>=0 as massas retiradas dos triplos equilibrados admissíveis. Cada alteração absoluta é limitada pelo W correspondente (b em [0,2]). Permitir u negativo não prejudica a desigualdade a seguir. Defina C'=sum x_l; V_p=sum_{q admissível} W(pq). Ponha X0=n² ou qualquer X0<=n², X0>1, e

    y(p) = (5 log p/log X0 - 1)_+/2.

Para qualquer triplo T=pqr admissível, sem hipótese de distribuição,

    sum_{p|T} y(p) >= (5 log T/log X0 -3)/2 > 1.

Logo y é uma cobertura fracionária do hipergrafo, com h_T=0 na dualidade da etapa 67. Se as incidências individuais são preservadas, então

    L <= sum_p V_p y(p),
    C' <= 2 sum_p V_p y(p).

A primeira desigualdade vale para o máximo L sem a igualdade de log da etapa 67, porque sum a_T <= sum_T a_T sum_{p|T}y(p) <= sum V_p y(p). A segunda limita a massa de primos removível. Pode-se retirar os vértices que não pertencem a nenhuma aresta com capacidade positiva, e combinar esta cota com as majorantes anteriores. Para o agregado não precisamos conhecer os vértices ativos.

**Versão robusta, com apenas um momento escalar.** Ponha K_y(t)=sum_{p<=n,p|t} y(p). Nos setores alterados, cada semiprimo admissível tem só p curto; cada triplo tem três primos curtos e A0=-2; cada primo tem K_y=0, A0=1. Portanto

    Delta A0 = -C' + 2 sum_T a_T,
    Delta K_y = sum_{pq} y(p) u_{pq} - sum_T a_T sum_{p|T} y(p).

A não negatividade de a_T e y(p), mais u_{pq}<=W(pq), dão a desigualdade pontual exata

    C' <= 2 sum_p V_p y(p) - 2 Delta K_y - Delta A0.       (1)

Não é preciso preservar massa total, A, as marginais conjuntas ou todas as incidências individualmente para (1). Basta controlar A0 e o momento curto ponderado K_y. Não permitimos adicionar massa nos triplos nesta prova; setores adicionais não foram tratados. Os quadrados próprios não são alterados.

## 2. Cota agregada uniforme em D,z

Fixe N, X=N² e as N janelas N<=n<2N. Use X0=X comum a todas as janelas. Deixe D>=n e z variar arbitrariamente por janela, e mesmo os pesos artificiais variar por inteiro. Escreva C=sum_{X<l<4X, l primo}W(l), C'=soma agregada removida. Se os dois momentos da desigualdade (1) forem preservados no agregado a menos de o(X/log X), segue

    C' <= 2 sum_{X<pq<4X,p<q} W(pq) y(p) + o(X/log X).

Retiramos as restrições D,z para obter uma majorante POSITIVA. A função y vale zero para p<=X^(1/5), logo estamos afastados dos pequenos fatores. Pela etapa 58, seção 2 (lema bilinear, conferido de novo nesta rodada), para cada frequência inteira fixa k!=0,

    sum_{X<pq<4X,p<q} y(p) exp(2pi i k sqrt(pq)) = o(X/log X).

De fato divida p,q em blocos diádicos V,U respectivamente: U>>sqrt X, V>>X^(1/5) nas caixas não nulas, UV~X. Os coeficientes são separáveis e limitados uniformemente (p<2sqrt X). Cauchy-Schwarz em q remove o coeficiente do lado longo; o teste da segunda derivada da fase k(sqrt p-sqrt p')sqrt q fornece a cota normalizada ao quadrado O_k(1/V+X^(1/4)/U+X^(-1/4)), tal como na etapa 58. Os cortes pq in (X,4X), q>p dão interseções de intervalos. A economia de potência absorve os O(log² X) blocos.

Para a frequência zero, a faixa sqrt X<=p<2sqrt X contribui O(X/log² X) pelo TNP. Para X^(1/5)<p<sqrt X, o TNP uniformemente em p dá a contagem de q em (X/p,4X/p) igual a (3+o(1))X/[p log(X/p)]. Com u=log p/log X, soma parcial e o TNP dão a medida de reciprocidade du/u no intervalo compacto [1/5,1/2]. Logo

    sum_{X<pq<4X,p<q} y(p) / (3X/log X)
       -> I = integral_{1/5}^{1/2} (5u-1)/(2u(1-u)) du.

A transferência para W é válida para qualquer kernel fixo contínuo periódico não negativo de integral 1: aproximação trigonométrica uniforme e |{sqrt t}-v(t)|<=1/(4H). A massa não ponderada com y é O(X/log X), logo os erros de aproximação são pequenos nessa escala. Para C, o teorema de Tolev (l=1, alpha=1/2) implica equidistribuição da fase dos primos, de onde C~3X/log X pelo TNP. Não usamos distribuição em janelas individuais.

Integração por frações parciais:

    2I = integral_{1/5}^{1/2} [-1/u+4/(1-u)] du
       = 4 log(8/5) - log(5/2)
       = log(8192/3125)
       = 0.963723785... < 0.964.

Concluímos, uniformemente em todos os D>=n e z admissíveis e nas perturbações da classe,

    limsup C'/C <= log(8192/3125) < 0.964.

Assim, pelo menos 3.6% da massa de contagem ponderada dos primos permanece assintoticamente no bloco (liminf). Não há contramodelo da classe que elimine todos os primos e conserve os dois momentos com erro o(C), nem mesmo se só se exigir conservação agregada. A conclusão é mais forte que a insuficiência empírica da etapa 67, e não depende de limitar a rugosidade por n^c. Os certificados de remoção individual da etapa 67 continuam válidos.

Se C'=C, (1) implica a forma equivalente

    limsup (2 Delta K_y + Delta A0)/C <= log(8192/3125)-1 < -0.036.

A marginal K_y é uma combinação por somação parcial das marginais curtas da etapa 62: em cada janela y tem variação e supremo O(1), logo o erro o(H/log n) da etapa 62, para Q=1, permanece o(H/log n), também ao somar sobre as N janelas. A0 tem precisão correspondente pela etapa 63, sujeita à sua revisão independente. O certificado de capacidade em si não pressupõe nenhuma dessas duas assíntotas. Assim a informação separadora é acessível, mas a majorante de capacidade continua agregada. Não se divide por C de uma janela que possa não conter primos.

## 3. Referências consultadas

- Graham e Kolesnik, Van der Corput's Method of Exponential Sums, teorema 2.2, p.8, https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf ; página conferida visualmente nesta rodada.
- D. I. Tolev, On the joint distribution of the fractional parts of different prime powers (1989), pp.192–193, DOI 10.1070/RM1989V044N06ABEH002296; https://www.mathnet.ru/links/1e8408f72e7dfa4127bc4f681755c2d4/rm1951_eng.pdf#page=1 ; texto do teorema recuperado; tentativa de inspeção visual redirecionou ao portal Math-Net. Usamos apenas a consequência qualitativa de equidistribuição.
- Etapa 58, lema bilinear e transferência do kernel. As deduções de cobertura dual não são atribuídas a esses autores.

## 4. Testes realmente executados

hypergraph_log_dual_test.js, corpo de run executado em V8 antes de publicação da representação textual. SPF até 2048²-1, quatro blocos N=128,256,512,1024, total 1920 janelas. Para cada triplo equilibrado, a cobertura é verificada exatamente em BigInt tanto com X0=n² quanto com X0=N²: se A é o conjunto dos fatores p com p^5>X0, a desigualdade sum y>1 equivale a prod_{p in A} p^5 > X0^(|A|+2). 328658 verificações dessa desigualdade e 987561 da geometria dos semiprimos e triplos. A margem do limite foi certificada por duas desigualdades racionais: use log(8192/3125)=2 sum_{j>=0} (5067/11317)^(2j+1)/(2j+1). Com 16 termos, o resto é <=2 s^33/[33(1-s²)], s=5067/11317. Arredondando cada parcela para baixo e para cima em unidades de 10^-18, obtivemos os limites 963723785108559516/10^18 e 963723785108790380/10^18, estritamente entre 0.963 e 0.964. Estes testes não certificam a equidistribuição nem o limiar assintótico.

Tabela em ponto flutuante, para D=n e sem restrição z além de fatores primos distintos. U_bloco=2 sum_{p<q}W y_X; U_local usa y_n; U_antigo é o mínimo de massa de arestas e capacidade de vértices da etapa 67 multiplicado por 2, após remover arestas com algum V_p=0; U_refinado é o mínimo de U_antigo e a nova cota local sobre vértices ativos. Razões em relação à massa C do bloco.

|N|janelas|semiprimos|triplos|U_bloco/C|U_local/C|U_antigo/C|U_refinado/C|janelas com C>U_refinado|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|128|128|11443|2090|1.030708|0.855217|0.131842|0.120478|128|
|256|256|42845|8264|1.030126|0.866996|0.165788|0.157017|256|
|512|512|161138|31684|1.042852|0.896003|0.167708|0.166089|512|
|1024|1024|607806|122291|1.046335|0.911394|0.195247|0.195158|1024|

Os cálculos de W, logs e razões são diagnósticos numéricos, não certificados intervalares. Não foi resolvido o LP ótimo. O limite analítico é demonstrado separadamente.

## 5. Decisão e limite

O novo certificado resolve a insuficiência agregada da classe de sinais da etapa 67, não a barreira de paridade geral. Setores de quatro ou mais fatores, mudanças de sinal nos triplos, ou outros semiprimos podem exigir outro certificado. A desigualdade (1) é pontual, mas a avaliação de seu lado direito abaixo da massa real de primos é apenas agregada. Ela não é uma cota da parcela física E_Q^sf e não implica Legendre. Próxima direção: testar uma extensão de cobertura para setores superiores e avaliar se a capacidade pode ser controlada sem referência à contagem local de primos. Sem originalidade estabelecida, revisão independente, limiar efetivo, Lean, merge, PR ou build remoto solicitado. RH e Legendre permanecem em aberto.
