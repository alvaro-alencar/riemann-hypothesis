# Etapa 100 — Cancelamento em blocos de comprimento potência, por densidade de zeros e primeira derivada

13/12/2026. HEAD inicial a35d8736b30a1236a74e7e07569062806e6635b4 (99), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Lidas 98,99 e 40. Mantemos as âncoras de 98/99 e o kernel original. Esta rodada resolve a limitação específica de 99 (só blocos N/log^B N), combinando o teorema de Ramachandra com a densidade de zeros de Guth–Maynard e uma nova economia na fase bilinear em cascas finas. Não resolve a janela individual; resultado incondicional quanto a RH, não usa 65/77 e depende dos controles de defeitos quadráticos de 97/99. Sujeito a revisão independente.

## 1. Resultado

Conserve N<=n<2N, L=log log N, P0=log²(2N), Z=N^(1/L²), P0<p<q<=Z, d=pq, t=dUV, P^-(UV)>q, mu²(t)=1. Defina tau(x)=max(0,min(2log p,log d-|x|)), H_n=2n+1, w(v)=30v²(1-v)². C_w e S_w são os contrastes de 99: peso w((t-n²)/H_n)tau(log(U/V)) multiplicado, respectivamente, por lambda(U)lambda(V) e lambda(V). Pela simetria e multiplicatividade completa, S_w é a contribuição assinada real do setor par restrito às âncoras; B_w^+=(B_w+C_w)/2. Todos os pares são ordenados.

Para cada theta fixo com 17/30<theta<1, qualquer I=[n0,n1) de bases inteiras em [N,2N), comprimento M>=N^theta, H_I=n1²-n0², temos uniformemente em I:

    sum_I C_w=o_theta(H_I), sum_I S_w=o_theta(H_I).            (1)

Também sum_I B_w^+ ~ exp(-2 gamma) H_I L, pelo majorante/assíntota positiva uniforme de 97–99. O filtro primorial Q_* de 82/83 permanece inativo nestas âncoras, não se afirma uniformidade dos contrastes em Q arbitrário. A etapa 99 exigia M>=N/log^B N para algum B fixo. Agora, por exemplo, M>=N^0.57 é admissível. Não se afirma o resultado no expoente de fronteira 17/30.

## 2. Modo zero: teorema de Liouville com resto aditivo, uniforme em intervalos

A entrada clássica é Ramachandra, Some problems of analytic number theory, Acta Arith. 31 (1976), 313–324, teorema principal (10), p.315. Para F=P_1 P_2 P_3 F_0 como ali definido, se N_zeta(sigma,T)<<T^[B(1-sigma)](log T)^D (só zeta é necessária aqui), o erro da soma curta é O_eps(y exp(-(log x)^(1/6))+x^(1-1/B+eps)) para 1<=y<=x, além do integral C_0 de (9). Para Liouville use F(s)=zeta(2s)/zeta(s), P_1=zeta(s)^(-1), P_2=P_3=1, F_0=zeta(2s), que tem coeficientes 1_square limitados por 1 e convergência absoluta para Re s>1/2. F é holomorfa num disco suficientemente pequeno em torno de 1 (zero de F em 1); o integral é zero por Cauchy, fechando o contorno no ponto removido onde não há singularidade. Não precisamos derivar a cota de lambda a partir de prefixos de mu.

Para B=12/5, Remark 5 de Ramachandra dá o expoente 7/12+eps. Mais importante, Guth–Maynard, New large value estimates for Dirichlet polynomials, Annals of Mathematics 203 (2026), 623–675, DOI 10.4007/annals.2026.203.2.6, equação (13.3) da versão arXiv v2 p.50, estabelece

    N_zeta(sigma,T) << T^[(30/13+o(1))(1-sigma)] (log T)^O(1).

Usamos ESPECIFICAMENTE (13.3), não apenas (1.4), onde o o(1) aditivo no expoente seria insuficiente quando sigma se aproxima de 1. Para cada B>30/13 fixo, (13.3) implica a hipótese (6) de Ramachandra com B e algum D fixo, ajustando constante para T limitado. A simetria e contagem global O(T log T) cobrem sigma<=1/2 se necessário (B>2); a região sigma>=1/2 é a relevante. Como 1-13/30=17/30, para qualquer eta>0 e A fixos resulta

    |sum_{x<v<=x+y} lambda(v)| <<_(eta,A)
           y/(log x)^A + x^(17/30+eta).                    (2)

Escolha B suficientemente perto de 30/13 e eps suficientemente pequeno; absorva o erro exponencial em log^-A. Para 0<=y<1 use O(1); para y>x, quando necessário, subdivida em intervalos sucessivos de comprimento <=extremo inicial. No domínio abaixo os extremos variam por fator N^o(1); há O(log N) subdivisões, absorvíveis com uma fração de eta no erro algébrico. O termo proporcional a y conserva log x~log N.

O resultado de Matomäki–Teräväinen (JEMS 25 (2023), Teorema 1.1) para mu em intervalos de expoente >0.55 tem economia log^(-1/3+eps). Não o usamos para reivindicar theta>0.55 com as mesmas âncoras: a expansão de Bonferroni e a soma de pesos perdem potências de log. A decisão foi escolher a entrada de densidade com economia arbitrária em log e expoente ainda menor que 7/12, não alegar transferência automática da melhor cota de mu.

## 3. Exclusão uniforme dos primos <=q

Para qualquer eta>0 e A fixos, q<=Z, intervalo J=(x,x+y] dentro de [N/(2Z²),4N], provamos

    |sum_{v in J,P^-(v)>q}lambda(v)|
          <<_(eta,A) y/(log N)^A + N^(17/30+eta).          (3)

Se r(v)=#{prime l<=q:l|v}, use o polinômio de Bonferroni P_k(r)=sum_{j<=k}(-1)^j binom(r,j) com k par da ordem C_A log log N. Temos |1_{r=0}-P_k(r)|<=binom(r,k). A soma do erro em J é limitada por

    sum_{e sf,omega(e)=k,P^+(e)<=q} (y/e+1)
        <= y (sum_{l<=q}1/l)^k/k! + N^o(1)
        <<_A y/log^(A+2) N + N^o(1).

A contagem de todos os e com omega<=k é <=Z^k=N^o(1), pois e<=Z^k (constantes fixadas antes de N). Esta parcela +1 é indispensável em intervalos curtos. A multiplicatividade completa cancela mu(e)lambda(e)=1, logo a soma truncada assinada é EXATAMENTE sum_e sum_{x/e<v<=(x+y)/e}lambda(v). Para todos e, x/e=N^(1-o(1)) até fatores constantes, e o extremo superior <=4N; aplique (2) com eta/2, A+2. O termo proporcional a y soma <=y/log^(A+2) N prod_{l<=q}(1+1/l)<<y/log^(A+1) N; os erros algébricos N^(17/30+eta/2) somados N^o(1) vezes são O(N^(17/30+eta)). Assim (3). Extremos abertos e fechados diferentes custam <=2, absorvidos no erro; não se exige comprimento mínimo de J.

Fixe p,q, camada 0<=s<2log p e U. O conjunto de V é intervalo definido por n0²<dUV<n1² e exp(s)/d<U/V<d exp(-s), dentro de [N/d,2N]. Seu comprimento y_U<=H_I/(dU). Aplique (3), mantendo ou não lambda(U), e somando U. A soma dos comprimentos <=O(H_I log(2d)/d). Há <=2N possíveis U. Integre s até 2log p e some p,q. Usando sum_{p<=Z}1/p=O(L), log(2d),log p=O(log N), temos modo zero para ambos contrastes:

    <<_(eta,A) H_I log^(2-A)(2N) L²
                  + N^(1+17/30+eta+o(1)).                 (4)

Para M>=N^theta, H_I>=2NM, escolha eta<theta-17/30 e A>3; (4)=o_theta(H_I). O argumento inclui as camadas muito estreitas, sem impor um comprimento mínimo uniforme a cada intervalo de V.

## 4. Modos não nulos em cascas finas

A série absolutamente convergente de 99 para w({sqrt(t)}) tem c_h=-720/(2pi h)^4, h!=0. A diferença em relação ao kernel físico é O(1/N), e a massa triangular de 97–99 é O(H_I L); o erro é o(H_I). Trabalharemos no modelo relaxado sem mu²(t)=1 durante a estimativa de fase, como 99; removemos os defeitos no final.

Para M>=N^0.9, basta a cota O(N^(7/4+o(1))) de 99 para a soma de modos não nulos. Para M<=N^0.9, corte frequências em K=floor(N^0.05). Fixe p,q,s, e para cada V defina J(V) como intervalo de U admissíveis. Permita coeficientes alpha(U),beta(V) arbitrários de módulo <=1 (incluindo os filtros rugosos e Liouville). Seja T_h a soma de alpha(U)beta(V)e(h sqrt(dUV)) sobre essas testemunhas da camada. O suporte dá N/d<U,V<2N. Cauchy-Schwarz e expansão em U fornecem

    |T_h|² <= 2N sum_{V,V'} |sum_{U in J(V) intersect J(V')}
            e(h sqrt(d)(sqrt(V)-sqrt(V'))sqrt(U))|.         (5)

A diagonal tem O(N(M+1)) termos dentro do somatório: cada J(V) tem comprimento <=H_I/(dV)<=4M, pois dV>N. Se a interseção contém algum U, k=|V-V'|<H_I/(dU)<=4M. Para k>0, fase f(U) tem derivada monotônica, com

    |f'(U)|= |h| sqrt(d) k/[2 sqrt(U)(sqrt(V)+sqrt(V'))],
    |h|k/(8N) <= |f'(U)| <= |h| d^(3/2) k/(4N).

Os limites valem no intervalo inteiro entre os U admissíveis. Para 1<=|h|<=K, d<=Z²=N^o(1), M<=N^0.9, a cota superior é O(N^(-0.05+o(1)))<1/2 para N grande. A distância ao inteiro mais próximo coincide com |f'|. Pelo teorema de primeira derivada de Kusmin–Landau (Graham–Kolesnik, Theorem 2.1, p.7), a soma interna é O(N/(|h|k)), inclusive intervalos unitários. Ao contrário da segunda derivada utilizada em 99, aqui NÃO há necessidade de tratar ressonâncias com inteiros não nulos: a própria casca limita k. Há O(N) pares para cada k. Portanto

    |T_h|² << N²(M+1) + N³ log(2M)/|h|,
    |T_h| << N^(3/2) sqrt(log(2N)).                         (6)

A economia alcança todos os M>=N^(1/2+eps), para a parte oscilatória somente. Integre s, some as <=Z² âncoras e os coeficientes absolutamente somáveis c_h. O custo é O(N^(3/2+o(1))), o(H_I) para M>=N^theta. Para a cauda |h|>K, pode-se usar mesmo a contagem bruta O(N(M+1)) de testemunhas por âncora e camada; após integrar s e somar âncoras custa O(NM N^o(1) K^-3)=o(H_I). Nenhuma necessidade de presumir cancelamento de Liouville nos modos não nulos.

## 5. Restauração e limites

As etapas 97/99 majoram por o(H_n) uniformemente em N<=n<2N os defeitos de liberdade de quadrados das testemunhas nestas âncoras, para peso 1 ou w. Reutilizamos essa cota em módulo para os contrastes, somando sobre I; não tratamos os quadrados próprios R_Q da inversão 35/40. Os quadrados t=j² internos que foram incluídos nos modos relaxados têm O(M+1) valores e cada um tem <=tau_div(t) testemunhas (p,q determinados pelo menor e segundo menor fatores distintos se rugosidade; no relaxado também necessariamente p,q ocorrem uma vez). Seu peso O(log N) dá O((M+1)N^o(1))=o(H_I). Também o kernel periódico se anula nesses quadrados quando tomado como soma completa de Fourier. Assim os contrastes restaurados obedecem (1), e a identidade do projetor de 99 dá a média par declarada.

O resultado é cancelamento assinado sobre todo bloco de comprimento potência acima de 17/30, não uma estimativa da soma dos módulos nem da distribuição das janelas individuais. Mesmo a parte oscilatória aqui ainda tem barreira 1/2 para esta cota; para o modo zero a barreira é 17/30. Não afirmamos que sejam ótimas. Não controlamos a contribuição fora das âncoras, semiprimos, quadrados próprios R_Q, nem E_Q/H<2. Não há revisão independente, prioridade científica ou certificação Lean. Legendre e RH permanecem em aberto.

## 6. Fontes e testes

- K. Ramachandra, Some problems of analytic number theory (1976), https://matwbn.icm.edu.pl/ksiazki/aa/aa31/aa3142.pdf , pp.314–317, teorema principal (10) e Remark 5, conferidos visualmente.
- L. Guth, J. Maynard, New large value estimates for Dirichlet polynomials, Annals 203 (2026), https://annals.math.princeton.edu/2026/203-2/p06 ; versão https://arxiv.org/pdf/2405.20552 (v2), p.50, (13.3) conferida visualmente. A tentativa anterior de screenshot no repositório Oxford falhou; a versão arXiv abriu.
- Graham–Kolesnik, Van der Corput's Method of Exponential Sums, Theorems 2.1,2.2, pp.7–8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf , conferidos visualmente.
- Matomäki–Teräväinen, On the Möbius function in all short intervals, JEMS 25 (2023), https://ems.press/journals/jems/articles/4411198 , Teorema 1.1 p.1208 conferido visualmente no PDF https://www.utupub.fi/server/api/core/bitstreams/86f2ff42-3b9d-4d03-bcdd-a054f7208d73/content ; consultado para comparar a economia disponível, não usado na demonstração.

Executado efetivamente o corpo run de thin_shell_first_derivative_test.js em V8 antes da publicação da mesma representação textual. Saída:

{
  "intervalCases": 630,
  "bonfTerms": 56671,
  "pointChecks": 552703,
  "convolution": 630,
  "rows": 10691,
  "points": 162438,
  "overlaps": 240488,
  "phaseTerms": 1783925,
  "firstDerivativeChecks": 232739,
  "nontrivialChecks": 55007,
  "energyChecks": 36,
  "maxEnergyError": 2.3101165425032377e-9,
  "maxDerivativeRatio": 0.7850017454691397
}

Testes de intervalos arbitrários com Bonferroni, expansão assinada, momentos e contagem de múltiplos em aritmética inteira exata (Number abaixo de 2^53). Testes de bandas com camadas log k e limites inteiros exatos, interseções e distância k entre índices, expansão de energia com coeficientes limitados, derivadas e diagnósticos de Kusmin–Landau em ponto flutuante com tolerâncias explícitas. Os testes usam âncoras pequenas artificiais; não certificam os teoremas analíticos, os parâmetros assintóticos, nem demonstram cancelamento aritmético individual. Sem execução separada em Node/Lean. Sem merge, force, PR upstream, build remoto oneroso solicitado ou despesa externa.
