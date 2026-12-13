# Etapa 114 — Transferência L2 de RH e obstrução da cauda de Stepanov

13/12/2026. HEAD inicial 22809eec37165bc75a0c050e631d8d315dcd4c73 (113), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 35,110,112,113. Mudança deliberada: separar o que RH já oferece ao kernel do que precisaria vir de uma extensão do mecanismo de Alpöge–Claude. Nesta etapa nenhuma demonstração nova de RH; o novo resultado semiprimo é explicitamente condicionado a RH, para tornar auditável a dependência lógica, ainda que a prova externa anunciada em 20/11 tenha verificações formais independentes publicadas.

## 1. Resultado quantitativo

Use H=2n+1, W_n(t)=30v²(1-v)², v=(t-n²)/H, zero fora da janela, e

    U(n,c)=sum_{n²<pq<(n+1)², p<q primos, p<=n^c} 2log p W_n(pq),
    L(c)=2log(2/(2-c)), 0<=c<=1.

Com a hipótese RH e a cota pontual incondicional da Etapa 110, provamos

    [(1/N) sum_{N<=n<2N} sup_{0<=c<=1}|U(n,c)/H-L(c)|²]^(1/2)
         << log log N / log N.                                  (1)

Assim todo o setor semiprimo livre de quadrados, não apenas a fração 79.35% da Etapa 113, concentra-se em torno de 2log 2. Para T>2log 2 fixo,

    (1/N) #{N<=n<2N: U(n,1)/H>=T}
         <<_T (log log N/log N)^2.                              (2)

Por Etapa 112, (1) em c=1 e (2) valem também substituindo U por F_{Q_*} ou min_{Q<=n^D} F_Q (D fixo), pois o erro de substituição pontual é O_D(log log n/log n) após normalização. A cota NÃO se refere a E_Q inteiro nem a todas as janelas. Não se presume o lema recíproco assinado 105–108 nem a média global da Etapa 58.

## 2. Entrada analítica e remoção de potências

Escreva L=log N nesta seção (distinto da função L(c)), P=N/L^7. Para cada primo p<=P, congele Y=N²/p e h=floor(N/(p L^3)). Assintoticamente h>=L^4/2, h<=sqrt(Y), log Y~L, e h é inteiro. Por Selberg (1943), sob RH,

    integral_1^T |psi(x+h)-psi(x)-h|² dx << T h log² T, 1<=h<=T.

Fonte da formulação exata: Languasco–Zaccagnini (2014), eq.(22), p.8 do PDF arXiv:1212.5704v2, com J definido na p.1. Para h inteiro, a diferença de psi é constante em [k,k+1), salvo extremos nulos para a integral. Portanto a soma sobre inteiros Y<=x<=4Y tem a mesma cota O(Yh L²), aplicando o resultado até ceil(4Y)+1.

Para x nesse bloco, theta(x+h)-theta(x)=log x (pi(x+h)-pi(x))+O(h²/Y): cada primo tem log q-log x<=h/Y e há no máximo h inteiros. Para cada expoente j>=2, a raiz j-ésima percorre intervalo de comprimento <=h/(2sqrt Y)<=1/2 (derivada máxima para j=2, Y grande). Assim a diferença psi-theta no intervalo é O(L²), usando O(L) expoentes e peso O(L) por base. Defina e_p(x)=pi(x+h)-pi(x)-h/log x. Divisão por log x~L e quadrado da soma de erros dão

    sum_{Y<=x<=4Y, x inteiro} |e_p(x)|² << Yh+Y L² << Yh.        (3)

Não se substitui a estimativa de RH para psi por uma estimativa pontual para pi. A entrada (3) é média quadrática.

## 3. Transferência para bases discretas e soma sobre p

V_n(x)=W_n(px), S_{p,n}=sum_{q primo}V_n(q). Para p<=P todos os q do suporte excedem p. A identidade de Fubini e o argumento Lipschitz da 113 dão

    S_{p,n}=(1/h) sum_x V_n(x)[pi(x+h)-pi(x)]+O(h).

Detalhe: V é 15p/H-Lipschitz e tem suporte de comprimento H/p. Cada deslocamento j<=h custa O(pj/H); há O(H/p+h+1)=O(H/p) inteiros relevantes, pois h<=H/p. Depois de dividir por h, o erro é O(h). A soma de V é H/p+O(1) por variação total limitada. Como log x=log(n²/p)+O(1/N) no suporte, a contribuição determinística após normalização por H difere de 1/[p log(n²/p)] por O(1/(N L)), uniformemente.

Para preservar L2, Cauchy–Schwarz na soma sobre x, usando altura <=15/8 e O(H/p) pontos, dá

    |(1/(Hh)) sum_x V_n(x)e_p(x)|²
        << (1/(H p h²)) sum_{x no suporte de V_n}|e_p(x)|².

Os suportes positivos para n=N,...,2N-1 são disjuntos e contidos em Y<=x<=4Y. Somando em n e dividindo por N, a cota acima e (3) dão O(Yh/(N² p h²))=O(1/(p² h)). Seja ||.||_2 a norma quadrática com medida uniforme nas N bases. Logo

    ||S_{p,n}/H-1/[p log(n²/p)]||_2
         << 1/(p sqrt h) + h/N + 1/(N L).                      (4)

Importante: o fator 1/p decorre de dois usos da escala do suporte, um na dimensão da soma e outro em Y=N²/p. Não basta restringir uma exceção de medida pequena aos pontos n²/p.

Para qualquer corte móvel c, o módulo do erro somado sobre p<=min(P,n^c) é no máximo a soma dos módulos de todos os erros de p<=P. Pela desigualdade triangular de L2, o supremo sobre c tem norma limitada pela soma de 2log p vezes (4). Mertens e Chebyshev por soma parcial dão

    sum_{p<=P} log p/(p sqrt h)
        << L^(3/2)/sqrt N sum_{p<=P} log p/sqrt p << L^-2,
    sum_{p<=P} log p h/N << L^-3 sum_{p<=P} log p/p << L^-2,
    sum_{p<=P} log p/(NL) << P/(NL)=L^-8.

Logo o erro L2 da aproximação determinística para todos os cortes truncados em P é O(L^-2).

## 4. Fechamento da fronteira e consequência

Mertens, sum_{p<=z} log p/p=log z+O(1), por soma parcial com f(t)=2/log(n²/t), crescente e O(1/L) para 1<=t<=n, dá, uniformemente em 1<=z<=n,

    sum_{p<=z} 2log p/[p log(n²/p)]
         = integral_1^z 2dt/[t log(n²/t)] + O(1/L)
         = L(log z/log n)+O(1/L).

A integral começa em 1, sem átomo artificial em 0; a constante de Mertens custa O(1/L) pela variação de f. A truncagem z=min(P,n^c) altera L(c) em O(log L/L), por Lipschitz de L(c) e log(n/P)/log n=O(log L/L). O restante aritmético também custa O(log L/L) PONTUALMENTE: aplique Etapa 110, eq.(1), com Q=1, eta=log(n/P)/log n (<=.1 para n suficientemente grande), e retenha apenas a=1. Neste caso A(pq)=2log p>0, logo a cota absoluta da 110 domina U(n,1)-U(n,log P/log n). Essa entrada usa Granville–Ramaré, Erdős–Turán e crivo de Selberg conforme demonstrado em 110; foi relida, não formalizada nem reprovada integralmente nesta rodada. Combinando os erros obtemos (1). Chebyshev em (1) com margem fixa T-2log 2>0 prova (2). Mesmo que a fração de exceções tenda a zero, ela pode conter infinitas bases.

## 5. Stepanov: o alvo global não se localiza por mera diferenciação

Fontes consultadas: nota do próprio Alpöge https://alpo.ge/remark.pdf p.1 (cadeia de theta lifts como substituto de multiplicidade em Stepanov); Rubinstein, An outline of the shortened proof of RH, v1.5.15, revisada 11/12, https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/rh-outline.pdf pp.6–7, eqs.(2.8),(2.9),(3.3), Teorema 3.2. A redução usa uma cota superior unilateral para uma cauda integrada de contagem de potências de primos inertes, e sinais de resíduos para afastar zeros, não uma cota para cada intervalo de comprimento sqrt X. Ainda não transferimos as cadeias de lifts ou os teoremas A,B,C ao kernel. O próprio guia não demonstra estes três teoremas.

Há uma obstrução concreta à tentativa de deduzir Legendre só de uma cota dessa cauda, mesmo bilateral. Considere uma medida discreta artificial com peso unitário em cada inteiro positivo. Para n=2^j, j>=2, X=n², H=2n+1, apague o peso dos H inteiros X+1,...,X+H e coloque peso 2 nos H seguintes. Os blocos [X+1,X+2H] são disjuntos. O acumulado M(t) é não decrescente; M(t)-floor(t) tem perfil triangular não positivo, de altura H, volta a zero fora de cada bloco e sua área absoluta é exatamente H² (também na versão integral em t, por constância entre inteiros). Logo a contribuição de cada bloco para

    R_model(y)=-integral_y^infinity (M(t)-t)/t² dt

é em módulo <=H²/X²=O(1/X), e o erro floor(t)-t custa <=1/y. Para cada y grande, os blocos futuros têm X em progressão geométrica de razão 4; o eventual bloco que contém y tem X~y. Assim R_model(y)=O(1/y) uniformemente, mais forte que a escala y^(-1/2+epsilon), apesar de todos os intervalos abertos entre esses quadrados não conterem massa alguma. Multiplicar M por uma constante positiva permite outra densidade principal. O sinal da cauda é não negativo neste exemplo. Também M(t)-t=O(sqrt t), portanto a mera cota clássica de erro acumulado na escala sqrt t não resolve o problema.

Isto é um CONTRAMODELO para uma implicação a partir da cota escalar e monotonicidade SOMENTE, não um contraexemplo a RH, à prova de Alpöge–Claude, ao Teorema 3.2 (que utiliza estrutura meromorfa aritmética), ou à conjectura de Legendre. Não reproduz os coeficientes de von Mangoldt, os caracteres ou os resíduos dos zeros. A lição é que qualquer transferência de Stepanov deve controlar uma versão genuinamente localizada do objeto ou usar outras restrições aritméticas; a ordem da cauda por si só é insensível a um buraco de largura sqrt X seguido de compensação.

## 6. Testes, fontes e limites

Código semiprime_rh_l2_transfer_test.js: corpo run executado duas vezes em V8, incluindo esta execução imediatamente antes da publicação. Parâmetros pequenos P=floor(N^.85), h=max(1,floor(N^.8/p)) são para álgebra e dados finitos, NÃO simulam a faixa logarítmica assintótica do teorema. Fubini, Lipschitz, Cauchy e perfil triangular foram testados em aritmética inteira exata (BigInt para os pesos). O erro e no teste de Cauchy usa centralização inteira floor(h/log Y); a desigualdade é algébrica para qualquer e. Enumeração independente por fatoração e médias usam logs e ponto flutuante, tolerância 1e-10. Nenhuma simulação de zeros, certificação Lean, validação da estimativa de Selberg ou teste que prove a assíntota.

Saída efetiva:

    {"windows":480,"pairs":58156,"fubini":10688,"cauchy":10688,"lipschitz":894524,"disjoint":10688,"triangle":132090,"rows":[{"N":32,"P":19,"rmsPartial":0.1323204169627046,"rmsFull":0.44486042029471434,"rmsAbsoluteSum":0.3059667627218289},{"N":64,"P":34,"rmsPartial":0.1031258717525032,"rmsFull":0.3852846536593434,"rmsAbsoluteSum":0.2768363663244747},{"N":128,"P":61,"rmsPartial":0.08689424488273428,"rmsFull":0.3251680505531551,"rmsAbsoluteSum":0.2902771865326566},{"N":256,"P":111,"rmsPartial":0.06719540655803503,"rmsFull":0.2891135866928721,"rmsAbsoluteSum":0.29429328136165156}]}

Fonte de (3): https://arxiv.org/pdf/1212.5704, p.8 eq.(22), conferida visualmente, que cita A. Selberg, On the normal density of primes in small intervals, and the difference between consecutive primes, Arch. Math. Naturvid. 47 (1943), 87–105. Fontes de 110 conforme aquele documento.

Estado de RH em 13/12/2026: o anúncio de 20/11 está documentado na nota original; a auditoria independente de Rubinstein da prova condensada reporta em 26/11 794 módulos compilados e rechecados, axiomas usuais e Comparator aceito (com ressalva de ausência de sandbox nessa execução; a página principal registra também auditoria de Sutherland com sandbox). https://mrubinst.github.io/grh-lean-compact-check/ ; https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/ . Clay em 04/12 reconhece a prova anunciada e formalmente verificada, mantendo o processo de avaliação e compreensão humana: https://www.claymath.org/news/millennium-prize-problems-update/ . Não repetimos aqui a afirmação indiscriminada de que RH e Legendre estão ambas simplesmente em aberto. A dependência de RH em (1) é classificação matemática da dedução, não nova avaliação da prova externa. Legendre não foi demonstrada.

Decisão: a concentração semiprima inteira sob RH é agora quantitativa, mas não pontual. A próxima investigação deve procurar a forma localizada da desigualdade automórfica, ou uma estimativa de momentos fortes que controle bases individuais; não inferir tal resultado da cauda global. E_Q total, R_Q pontual (sem melhoria nesta rodada), limiar efetivo, revisão independente, formalização Lean do Esmeralda e originalidade científica continuam pendentes. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
