# Etapa 119 — Concentração conjunta do setor par superior e barreira espectral do mínimo adaptativo

13/12/2026. HEAD inicial 9e0630049f87a4af8782bbe0b01e3d6097c954ee (118), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 35,64–65,77–78,82,84,108,111–112,116–118. Mudança fundamentada: antes de tentar uma soma direta com cofator primo longo (a fronteira algébrica da 118), transferir a informação já obtida para a totalidade ASSINADA do setor superior e verificar se o lema espectral novo bastaria para melhorar o orçamento quadrático adaptativo. A resposta à segunda questão é negativa na classe abstrata descrita abaixo. Não há nova prova de Legendre ou RH. A concentração é dedução condicional a RH e às entradas internas explicitadas; o contramodelo linear-algébrico é incondicional.

## 1. Concentração simultânea do setor com >=4 primos de expoente ímpar

Mantenha X=n², Y=(n+1)², H=2n+1, W(t)=30v²(1-v)², v=(t-X)/H no suporte, A(t), E_Q, R_Q e C_Q da etapa 35. Denote P(n)=sum_{p primo} log p W(p) e U_Q(n)=sum_{p<q, (pq,Q)=1} 2log p W(pq), U=U_1. Defina

    V_Q^sf(n)=sum_{mu²(t)=1, omega(t)>=4 par, (t,Q)=1} W(t)A(t),
    V_Q(n)=sum_{t=a² b, b sf, omega(b)>=4 par, (t,Q)=1} W(t)A(t).

A decomposição t=a²b é única, sem exigir gcd(a,b)=1. A soma V_Q inclui repetidos. Fixe eps=10^-5, delta=eps/2, Q0(n)=maior primorial <=n^delta, L=log N, l=log log N. Para N suficientemente grande ponha

    Z(n)=max( sup_{Q<=n^eps}|V_Q^sf/H-(1-2log2)|,
              sup_{Q<=n^eps, Q0(n)|Q}|V_Q/H-(1-2log2)| ).

Sob RH, com constantes independentes de N,

    sum_{N<=n<2N} (Z(n)-C l/L)_+² <= C' L².                (1)

Em particular para cada tolerância fixa eta>0, fora de O_eta(log² N) bases, simultaneamente TODAS as duas famílias de módulos acima têm setor superior dentro de eta de 1-2log2=-0.3862943611... . Para eta>=2C l/L vale a cota O(eta^-2 L²). Isso não pressupõe que cada setor de quatro, seis, oito etc. esteja concentrado isoladamente. A novidade no percurso é a conclusão sobre o setor assinado superior, inclusive módulos escolhidos a posteriori, com um único conjunto excepcional; o método não é uma nova estimativa de distribuição de primos.

### Prova

A etapa 65, na sua faixa Q<=n^eps, dá F_{1,Q}=2H+O(H exp(-c sqrt(log n))) incondicionalmente. O dobramento exato da 35, no suporte sf, fornece

    F_{1,Q}=P+U_Q+V_Q^sf.

Com efeito os compostos sf de paridade ímpar têm A=0, os primos na janela não dividem Q, e para os semiprimos sf A=2log p. Assim

    V_Q^sf/H = 2-P/H-U/H + O(l/L),                          (2)

uniformemente em n e Q, pela cota PONTUAL (1) da etapa 112 para U-U_Q (Q<=n^eps). Nenhuma união de eventos sobre Q. Para a família com repetidos, usamos a assíntota original, não a inversão da 64,

    A_Q=2 C_Q H+O(H exp(-c sqrt(log n))),   A_Q=E_Q+S_Q+R_Q,
    E_Q=F_Q+V_Q,

F_Q sendo o setor de núcleo semiprimo da 112, S_Q a massa de Lambda coprima da 35. Temos S_Q=P+O(log n loglog n) por contagem de potências próprias (cada expoente >=3 tem no máximo uma base na janela, expoentes pares não entram). Para Q0|Q, C_Q-1<=C_Q0-1=O(1/(L l)) pela etapa 82; R_Q<=R_Q0=O(H/(L l)) pela positividade e sua cota pontual. Além disso, por (5) da 112,

    |F_Q-U_Q|/H << sum_{a>=2,(a,Q)=1} d(a²)/a² + O_J(L^-J)
                <= sum_{a>=2,(a,Q0)=1} d(a²)/a² + O_J(L^-J)
                << 1/(L l).

O último passo é o produto de Euler residual da 112; a igualdade não é afirmada para Q arbitrário sem Q0|Q. Logo (2) vale também para V_Q na segunda família. Essa conclusão reutiliza as provas analíticas 64–65 e 110–112 (não integralmente revalidadas nesta rodada). É importante que a concentração seja de uma SOMA assinada, não da soma dos módulos dos coeficientes.

Pela etapa 118, lema (3) com d=1,c_1=1, a norma l² não normalizada de (sum Lambda(t)W(t))/H-1 é O(L), sob RH. A diferença para P/H é O(log n loglog n/H) pontualmente; sua norma l² no bloco é O(L l/sqrt(N)) e pode ser absorvida. Também pela etapa 118, (1), a norma l² de (|U/H-2log2|-C0 l/L)_+ é O(L). Em (2), use |x+y|<=|x|+|y|, mantenha o erro determinístico como um piso antes de tomar a parte positiva e aplique a desigualdade triangular de normas. Isso dá (1) com C suficientemente grande. Não se multiplica o erro uniforme por sqrt(N) nem se usa independência estatística.

### Consequência e diagnóstico local

Fora do conjunto excepcional de (1), para eta<(2log2-1)/2, V_Q^sf e V_Q nas famílias acima são negativos com margem fixa. Sua parte negativa total deve superar sua parte positiva em pelo menos (2log2-1-eta)H. Pelo contrário, numa eventual janela sem primo, (2) mostra que se U/H estiver a eta de 2log2, então todos esses setores superiores valem (2-2log2+O(eta+l/L))H, POSITIVO para eta pequeno. O salto necessário da massa assinada superior entre o centro e uma lacuna sem anomalia semiprima é exatamente uma unidade de H. Essa informação localiza o problema nos cofatores longos da 118; não elimina nenhuma exceção individual, nem melhora por si a cota clássica de frequência de lacunas sob RH. Não é legítimo substituir (1) por uma cota pontual para todas as bases.

## 2. Obstrução: o lema agregado de segundo momento sozinho não melhora a ordem log⁴ do mínimo adaptativo

A etapa 118 removeu um log log N do orçamento relativo do primorial, mas não do mínimo sobre todos os módulos. A seguinte construção mostra que não é suficiente aplicar indefinidamente o mesmo lema (3) a coeficientes fixos, mesmo se tivermos sua forma COMPLEXA integral, positividade e a cota superior elementar 4 para as dilatações.

Fixe delta>0, N grande, L=log N, Q0=maior primorial <=N^delta, z seu maior primo, s0=C_Q0-1. Pelo TNP, z~delta L, s0~1/(z log z), e para n em [N,2N) o orçamento ótimo s(n)=C_{Q_*(n)}-1~s0. Construiremos números reais não negativos b_d(n) (não são somas de von Mangoldt) tais que:

    b_d(n) <= 2/d para todo d,n,
    sum_n |sum_d c_d(b_d(n)-1/d)|² <= 4 L² sum_d |c_d|²/d  (3)

para quaisquer coeficientes complexos de suporte finito, inclusive em d<=N/log N. Defina o orçamento de modelo

    r_Q(n)=sum_{a>=2,(a,Q)=1} b_{a²}(n).

Ele tem r_{Q_*(n)}(n)=s(n) em TODAS as bases. Entretanto, para certa constante eta0>0 e pelo menos c_delta L⁴ bases,

    min_{Q<=n^delta} r_Q(n) <= (1-eta0) s(n).                (4)

Portanto, dentro dessa classe de dados, uma dedução de o(log⁴ N) exceções adaptativas para toda tolerância fixa é falsa. Isso não é cota inferior para o número de exceções REAIS da etapa 116; é uma obstrução lógica a melhorar sua ordem apenas pela informação em (3), não uma obstrução a Legendre ou aos teoremas espectrais.

### Construção

Seja K a maior potência de 2 que não excede a quantidade de primos em [z/2,z]. Então K~_ord z/log z pelo TNP (duas constantes de comparação, não uma equivalência de razão 1). Selecione K desses primos p_j, j=0,...,K-1. Escolha também K/4 primos q_i em (z,2z]; existem para z grande, K>=4. Considere a matriz de Walsh de ordem K,

    h_ij=(-1)^(produto escalar binário de i,j), 0<=i,j<K.

As linhas são ortogonais, pois somar o caráter binário não trivial sobre todos os j dá 0 por pareamento. A primeira linha é constante +1; todas as outras têm exatamente K/2 valores -1. Defina M=floor(L² z²/K). Para cada i=1,...,K-1 escolha M bases diferentes no bloco; é possível, pois (K-1)M=O_delta(L⁴)=o(N). Nas bases correspondentes à linha i defina

    b_(p_j²)(n)=(1+h_ij)/p_j²,

e b_d(n)=1/d em todas as demais coordenadas e bases. Os pesos alterados são exatamente zero ou o dobro do centro, todos os demais são centrais. Isto dá a positividade e o teto. As coordenadas alteradas estão dentro da faixa d<=N/log N.

Para (3) escreva v_j=c_(p_j²)/p_j², potencialmente complexo. A ortogonalidade das colunas da matriz COMPLETA implica sum_{i=0}^{K-1}|sum_j h_ij v_j|²=K sum_j |v_j|². Retirar a linha constante só reduz o lado esquerdo. Portanto

    sum_n |sum_d c_d(b_d(n)-1/d)|²
       <= M K sum_j |c_(p_j²)|²/p_j⁴
       <= 4 M K/z² sum_j |c_(p_j²)|²/p_j²
       <= 4 L² sum_d |c_d|²/d.

Isto vale inclusive para coeficientes assinados e combinações lineares de máscaras, sem assumir uma cota somente para cada coluna. A norma do operador inteiro é controlada.

Em qualquer linha não constante, retire do primorial Q0 os K/2 primos p_j cujo h_ij=-1, e inclua os K/4 primos q_i escolhidos. O módulo Q' assim obtido tem Q'<=Q0<=N^delta<=n^delta: o produto removido é >=(z/2)^(K/2), o incluído <=(2z)^(K/4), e (z/2)²>=2z para z>=8. Os primos removidos têm b_(p_j²)=0, logo não acrescentam massa de primeiro grau. Os primos incluídos suprimem v=sum_i q_i^-2>=K/(16 z²). Todas as demais mudanças ocorrem nos a compostos de fatores >z/2; sua massa absoluta é O(s0²). Para justificar, a soma U'=sum_{p>z/2}p^-2 é O(s0) pelo TNP, e a soma sobre compostos rugosos é <=sum_{k>=2}(U')^k=O(s0²), contando sequências ordenadas e permitindo repetições. As coordenadas compostas não foram alteradas. Assim

    r_Q' <= s0-v+O(s0²) <= (1-c)s0

para c>0 absoluto e z grande, porque K/z² é comparável a s0. Como s(n)~s0 uniformemente, (4) segue com eta0=c/2, e (K-1)M é comparável a L² z²~delta² L⁴. Para o primorial ótimo de cada n, todos os p_j estão excluídos, logo r_Q*(n)=s(n) exatamente. O modelo satisfaz também r_Q<=2(C_Q-1), mais forte que o teto de ordem 4 da etapa 82, e as caudas triviais positivas. Não afirmamos que preserve os vínculos aritméticos entre as diferentes dilatações, a mesma distribuição espectral em cada banda, os coeficientes de Mangoldt, ou a identidade de Liouville: são justamente informações que podem excluir o modelo.

## 3. Testes executados e fontes

Código higher_sector_adaptive_barrier_test.js, corpo run executado duas vezes em V8. A segunda execução precedeu a publicação do mesmo corpo. Crivo efetivo até 2.000.000. Para as identidades físicas, 240 janelas n=16,...,255, dez máscaras fixas 1,2,3,5,6,10,15,30,42,210; os pesos log p são substituídos por comprimento binário de p, aditivo nas valorações, para verificar as identidades algébricas EXATAMENTE. O corte de divisores é físico d<=n. Numerador inteiro do kernel quartico, somas BigInt; sem aproximação de fase ou de zeros. Testa-se a partição sf F=P+U+V e a diferença adaptativa V_Q-V_1=F_Q-F_1+U-U_Q, além da partição original A_Q=E_Q+S_Q+R_Q e E_Q=F_Q(núcleo semiprimo)+V_Q(núcleo superior).

Para o contramodelo, quatro valores z, matrizes reais de sinais com Gram inteiro exato, orçamento multiplicativo exato BigInt, 40 vetores inteiros de coeficientes transformados c_(p²)=p² v testados na desigualdade agregada. O parâmetro finito de energia L=z é uma PROXY e não uma simulação de N=exp(z/delta). As multiplicidades M são representadas como inteiros, não se aloca um vetor de trilhões de bases. O defeito relativo usa logs dos produtos de Euler e ponto flutuante com cauda majorada analiticamente por 2/M_crivo no logaritmo, não aritmética intervalar certificada. Não se confunde o número de linhas abstratas com janelas reais verificadas. A prova assintótica do contramodelo é a dedução acima, não extrapolação dos testes.

Saída efetiva:
{
  "windows": 240,
  "divisorChecks": 65040,
  "oddChecks": 19836,
  "partitionChecks": 15528,
  "maskChecks": 2400,
  "fullChecks": 2400,
  "gramChecks": 69952,
  "balancedRows": 340,
  "budgetChecks": 340,
  "energyChecks": 40,
  "defectChecks": 340,
  "rows": [
    {
      "z": 101,
      "K": 8,
      "balancedPatterns": 7,
      "multiplicity": "13007550",
      "abstractBadRows": "91052850",
      "minRelativeDefectLowerEstimate": 0.10446251388599545,
      "maxRelativeDefectLowerEstimate": 0.1047785765806555
    },
    {
      "z": 257,
      "K": 16,
      "balancedPatterns": 15,
      "multiplicity": "272654400",
      "abstractBadRows": "4089816000",
      "minRelativeDefectLowerEstimate": 0.0937897015863304,
      "maxRelativeDefectLowerEstimate": 0.09389408656673387
    },
    {
      "z": 1009,
      "K": 64,
      "balancedPatterns": 63,
      "multiplicity": "16195139415",
      "abstractBadRows": "1020293783145",
      "minRelativeDefectLowerEstimate": 0.11286382426256802,
      "maxRelativeDefectLowerEstimate": 0.11289079959254099
    },
    {
      "z": 4099,
      "K": 256,
      "balancedPatterns": 255,
      "multiplicity": "1102736393920",
      "abstractBadRows": "281197780449600",
      "minRelativeDefectLowerEstimate": 0.12339345311653155,
      "maxRelativeDefectLowerEstimate": 0.123400520811217
    }
  ]
}

Fonte primária reconferida: H. M. Bui, A. Florea, M. B. Milinovich, Negative discrete moments of the derivative of the Riemann zeta-function, Bull. London Math. Soc. 56 (2024), 2680–2703, Teorema 3.1, https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/blms.13092 (texto integral HTML, enunciado e sinal do termo fora da diagonal conferidos, DOI 10.1112/blms.13092). A fórmula ali é para quaisquer coeficientes complexos e assume RH. A passagem para (3) da etapa 118 é uma dedução do projeto, não atribuída diretamente aos autores. Para o TNP e produtos de Euler usamos as formas elementares de 82,112, já relidas; nenhuma nova entrada externa não verificada foi introduzida. A construção Walsh tem prova integral aqui.

Decisão: não insistir em melhorar o mínimo adaptativo relativo por um lema fixo de segundo momento, pois o contramodelo mostra exatamente a escala já obtida. O custo dos quadrados próprios para um primorial é pontualmente o(H), e portanto o setor com >=4 fatores ímpares de núcleo deve ser atacado nas possíveis exceções. A concentração conjunta acima é uma transferência quantitativa efetiva, mas não prova a cota pontual decisiva de E_Q, nem sequer para a máscara primorial, não elimina a última lacuna, não revalida os lemas internos anteriores, não certifica Lean, não estabelece prioridade científica ou nova prova de RH. Legendre permanece em aberto. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
